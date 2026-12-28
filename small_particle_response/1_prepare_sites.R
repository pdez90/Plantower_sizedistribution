# Step 1. Hourly tables for every site in one format: h (time, day, pa, rh, temp, dT, k) and X (particles per cm3 in each bin), D (diameters, um).
# Rscript 1_prepare_sites.R <London folder> <Manchester report folder> <ASCENT hourly_bins.rds> <ASCENT connect_days.csv> <Table Mountain folder> <output .rds>
suppressMessages(library(data.table)); a <- commandArgs(TRUE); LON <- a[1]; MAN <- a[2]; ASB <- a[3]; ASD <- a[4]; TM <- a[5]; OUT <- a[6]
utc <- function(x) as.POSIXct(x, tz = "UTC"); gz <- function(f) fread(cmd = paste("gzip -dc", shQuote(f))); num <- function(x) as.numeric(sub("d", "", x))
S <- list(); K <- list()                                        # rh, temp: regression; orh, otemp: outdoor air used for growth
put <- function(n, h, X, D, kappa) { ok <- complete.cases(h[, .(pa, rh, temp, orh, otemp)]) & rowSums(is.na(X)) == 0; h <- h[ok]; X <- X[ok, , drop = FALSE]
  o <- order(h$time); S[[n]] <<- list(h = h[o], X = X[o, , drop = FALSE], D = D, kappa = kappa) }
es <- function(t) 6.112 * exp(17.62 * t / (243.12 + t))
# ---- London
A <- fread(file.path(LON, "london_hourly_air.csv")); A[, time := utc(time)]; s <- gz(file.path(LON, "uk_air_smps_15min.csv.gz")); dc <- grep("^d[0-9]", names(s), value = TRUE)
for (cc in dc) if (is.character(s[[cc]])) set(s, j = cc, value = as.numeric(sub("^<0$", "0", s[[cc]])))
s[, end := as.POSIXct(as.Date(date, "%d/%m/%Y"), tz = "UTC") + as.integer(substr(time, 1, 2)) * 3600 + as.integer(substr(time, 4, 5)) * 60]; s <- s[complete.cases(s[, ..dc])]
U <- gz(file.path(LON, "uk_air_hourly.csv.gz")); U[, end := as.POSIXct(as.Date(date, "%d/%m/%Y"), tz = "UTC") + as.integer(substr(time, 1, 2)) * 3600 + as.integer(substr(time, 4, 5)) * 60]
U[, pm := suppressWarnings(as.numeric(pm25))]; cr <- sapply(-2:2, function(k) cor(A$PM2.5, U$pm[match(A$time, U$end + k * 3600)], use = "complete.obs")); SHIFT <- (-2:2)[which.max(cr)]
s[, hr := as.POSIXct(ceiling(as.numeric(end) / 3600 - 1e-6) * 3600, tz = "UTC", origin = "1970-01-01") + SHIFT * 3600]; H <- s[, c(.(n = .N), lapply(.SD, mean)), by = .(time = hr), .SDcols = dc][n >= 3]
h <- merge(A[, .(time, pa = pa_med, ref = PM2.5, rh = pa_rh, temp = pa_temp)], H[, .(time, row = .I)], by = "time"); h <- h[!is.na(ref)]
h[, `:=`(day = as.IDate(time), otemp = temp - 2.7, orh = pmin(100, rh * es(temp) / es(temp - 2.7)), vraw = rh * es(temp))]    # vapor pressure x 100, before the cap
put("London", h, as.matrix(H[h$row, ..dc]), num(dc) / 1000, .265)
num0 <- function(v) { v <- trimws(as.character(v)); b <- startsWith(v, "<") & !is.na(v); n <- suppressWarnings(as.numeric(sub("^<", "", v))); fifelse(b, .5 * n, n) }
q <- data.table(day = as.IDate(U$end + SHIFT * 3600), org = pmax(num0(U$org), 0), so4 = pmax(num0(U$so4), 0), no3 = pmax(num0(U$no3), 0)); q <- q[complete.cases(q), .(n = .N, org = mean(org), so4 = mean(so4), no3 = mean(no3)), by = day][n >= 18]
K$London <- q[, .(day, org, so4, no3, bc = NA_real_)]
# ---- Manchester, outdoor weather, three periods
M <- fread(file.path(MAN, "hourly_air.csv")); M[, time := utc(time)]; M <- M[, .(time, pa = pa_med, ref = PM2.5, rh = RelHumidity, temp = Temperature)][!is.na(ref)]
s <- gz(file.path(MAN, "smps_hourly.csv.gz")); s[, time := utc(time)]; s <- s[n >= 9]; dc <- grep("^d[0-9]", names(s), value = TRUE); for (v in dc) set(s, which(is.na(s[[v]])), v, 0); h <- merge(M, s[, .(time, row = .I)], by = "time")   # empty size bins lie outside the range measured that month: sums cover the measured range
h[, `:=`(day = as.IDate(time), orh = rh, otemp = temp, vraw = rh * es(temp))]; X <- as.matrix(s[h$row, ..dc]) / 64; P <- c("Manchester, to Aug 2020", "Manchester, Sep 2020 to 23 Aug 2021", "Manchester, from 24 Aug 2021")
p <- P[1 + (h$day > as.IDate("2020-08-31")) + (h$day >= as.IDate("2021-08-24"))]; for (n in P) put(n, h[p == n], X[p == n, ], num(dc) / 1000, .267)
C <- fread(file.path(MAN, "manchester_composition_daily.csv")); C <- C[n_acsm_h >= 18 & !is.na(Org) & !is.na(SO4) & !is.na(NO3), .(day = as.IDate(date), org = pmax(Org, 0), so4 = pmax(SO4, 0), no3 = pmax(NO3, 0), bc = pmax(BC, 0))]; for (n in P) K[[n]] <- C
# ---- ASCENT, outdoor regulatory weather
b <- readRDS(ASB); cd <- fread(ASD); NM <- c(Rubidoux = "Rubidoux", LookRock = "Look Rock", SouthDeKalb = "South DeKalb")
dens <- c(org = 1.4, as = 1.77, an = 1.72, bc = 1.8); kap <- c(org = .15, as = .5, an = .6, bc = 0)
kf <- function(d) { v <- cbind(d$org / dens["org"], d$so4 * 132.14 / 96.06 / dens["as"], d$no3 * 80.04 / 62 / dens["an"], fifelse(is.na(d$bc), 0, d$bc) / dens["bc"]); as.vector(v %*% kap / rowSums(v)) }
for (s0 in names(NM)) { i <- which(b$h$site == s0); h <- b$h[i]; h <- h[, .(time = hour, day = as.IDate(as.Date(day, origin = "1970-01-01")), pa, ref, rh = epa_rh, temp = epa_temp_c, orh = epa_rh, otemp = epa_temp_c, vraw = epa_rh * es(epa_temp_c))]
  cc <- cd[site == s0, .(day = as.IDate(as.Date(day, origin = "1970-01-01")), org, so4, no3, bc)]; h[, main := day %in% cc$day]; K[[NM[s0]]] <- cc; put(NM[[s0]], h, b$N[i, ], b$um, median(kf(cc))) }
# ---- Table Mountain; number converted from 0 C and 1013 hPa to the PurpleAir's temperature and pressure
rd <- function(x) { for (j in names(x)[-1]) set(x, j = j, value = suppressWarnings(as.numeric(x[[j]]))); x[, time := utc(DateTimeUTC)][] }
nd <- rd(fread(file.path(TM, "bos_neph_and_ambient.csv"))); pa <- rd(fread(file.path(TM, "bos_pa.csv"))); f <- file.path(TM, "bos_dmps.csv"); dm <- rd(fread(f, skip = 1)); D <- as.numeric(strsplit(readLines(f, 1), ",")[[1]][-1])
N <- as.matrix(dm[, paste0("N", 1:40), with = FALSE]) * log10(.8 / .01) / 39
h <- merge(merge(nd[bsp1_550 > 0 & bsp1_700 > 0 & !is.na(bsp10_550), .(time, b550 = bsp1_550, rh = RH_ambient, temp = T_ambient)], dm[, .(time, row = .I)], by = "time"),
  pa[, .(time, pa = (pm2_5_cf_1 + pm2_5_cf_1_b) / 2, ch = (p_0_3_um + p_0_3_um_b) / 2, stp = pressure / 1013.25 * 273.15 / (current_temp_C + 273.15))], by = "time")[!is.na(stp) & !is.na(ch)]
h[, `:=`(day = as.IDate(time), orh = rh, otemp = temp, vraw = rh * es(temp))]; put("Table Mountain", h, N[h$row, ] * h$stp, D, .27)
saveRDS(list(S = S, K = K), OUT, compress = FALSE)
for (n in names(S)) cat(n, "hours", nrow(S[[n]]$h), "bins", length(S[[n]]$D), "kappa", round(S[[n]]$kappa, 3), "\n")
