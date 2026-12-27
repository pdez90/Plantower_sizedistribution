# Manchester period comparisons with the SMPS change (23 to 24 August 2021) as the boundary, and the day counts
# behind the composition and calibration analyses. Run from this folder: Rscript manchester_period_boundary.R
# Needs data.table. Reads hourly_air.csv, smps_hourly.csv.gz, fidas_hourly.csv.gz, manchester_composition_daily.csv.
# Writes manchester_period_boundary.csv and manchester_day_counts.csv.
suppressMessages(library(data.table)); setDTthreads(2)
e <- new.env(); sys.source("manchester_shared_main.R", envir = e)   # loaders, Mie, response, daily(), lomo()
air <- e$air; F1 <- e$F1; S1 <- e$S1; qsca <- e$qsca; Sf <- e$Sf; Pf <- e$Pf; T16 <- e$T16; lomo <- e$lomo
met <- c("rh", "rh2", "temp"); rm <- function(z) sqrt(mean(z^2))
per_new <- function(d) fifelse(d <= as.IDate("2020-08-31"), "To 31 Aug 2020", fifelse(d <= as.IDate("2021-08-23"), "1 Sep 2020 to 23 Aug 2021", "From 24 Aug 2021"))
per_old <- function(d) fifelse(d <= as.IDate("2020-08-31"), "To 31 Aug 2020", fifelse(d <= as.IDate("2021-08-31"), "1 Sep 2020 to 31 Aug 2021", "From 1 Sep 2021"))

# hourly predictors -------------------------------------------------------------------------------------------
sc <- grep("^d[0-9]", names(S1), value = TRUE); Ds <- as.numeric(sub("d", "", sc)) / 1000; XS <- as.matrix(S1[, ..sc]) / 64   # dN/dlogD, 64 bins per decade
fc <- grep("^d[0-9]", names(F1), value = TRUE); Df <- as.numeric(sub("d", "", fc)); XF <- as.matrix(F1[, ..fc])
sig <- function(D, Tf) qsca(D) * pi / 4 * D^2 * Tf(D); vol <- function(D) pi / 6 * D^3
resp <- list(fig5 = function(d) Sf(d) * Pf(d), noatt = Sf, eq16 = T16)
# (a) SMPS alone, 0.0166 to 0.604 um, as in the London comparison
ks <- Ds >= .0166 & Ds <= .604
A <- data.table(time = S1$time, n = S1$n, V05 = as.vector(XS[, ks & Ds < .5] %*% vol(Ds[ks & Ds < .5])))
for (r in names(resp)) A[[r]] <- as.vector(XS[, ks] %*% sig(Ds[ks], resp[[r]]))
A <- A[n >= 9][, n := NULL]
# (b) SMPS below 0.453 um joined to FIDAS from 0.453 to 2.5 um
k1 <- Ds < .453; k2 <- Df >= .453 & Df < 2.5; k2v <- Df >= .453 & Df < .5
Bs <- data.table(time = S1$time, n = S1$n, V05 = as.vector(XS[, k1] %*% vol(Ds[k1])))
for (r in names(resp)) Bs[[r]] <- as.vector(XS[, k1] %*% sig(Ds[k1], resp[[r]]))
Bf <- data.table(time = F1$time, nf = F1$n, V05f = as.vector(XF[, k2v, drop = FALSE] %*% vol(Df[k2v])))
for (r in names(resp)) Bf[[paste0(r, "f")]] <- as.vector(XF[, k2] %*% sig(Df[k2], resp[[r]]))
B <- merge(Bs[n >= 9], Bf[nf >= 45], by = "time")
B <- B[, .(time, V05 = V05 + V05f, fig5 = fig5 + fig5f, noatt = noatt + noattf, eq16 = eq16 + eq16f)]

# the same hours with the PurpleAirs' own humidity and temperature (ends March 2022), as in the London comparison
airPA <- NULL; pw <- c("manchester_pa_weather.csv", "../london/manchester_pa_weather.csv"); pw <- pw[file.exists(pw)]; if (length(pw)) { W <- fread(pw[1]); W[, time := as.POSIXct(time, tz = "UTC")]
  airPA <- merge(air[, .(time, pa_med, ref)], W[, .(time, rh = pa_rh, temp = pa_temp)], by = "time") }
daily <- function(P, AIR = air) { h <- merge(AIR[, .(time, pa = pa_med, ref, rh, temp)], P, by = "time"); h <- h[complete.cases(h)]; h[, day := as.IDate(time)]
  d <- h[, c(.(nh = .N), lapply(.SD, mean)), by = day, .SDcols = setdiff(names(h), c("time", "day"))][nh >= 18]
  d[, `:=`(mon = format(day, "%Y-%m"), wk = as.integer(floor((as.integer(day) - 4) / 7)), rh2 = rh^2)]; setorder(d, day); d[] }
score <- function(d, sizes, period, BB = 2000) { y <- log(d$pa); E <- lapply(c(V05 = "V05", fig5 = "fig5", noatt = "noatt", eq16 = "eq16"), function(v) { x <- copy(d); x[, q := log(get(v))]; lomo(x, y, c("q", met)) })
  set.seed(1); g <- split(seq_len(nrow(d)), d$wk); w <- lapply(1:BB, function(b) unlist(g[sample.int(length(g), replace = TRUE)], use.names = FALSE))
  ci <- function(a, b) { bt <- vapply(w, function(i) rm(E[[a]][i]) - rm(E[[b]][i]), 0); c(rm(E[[a]]) - rm(E[[b]]), quantile(bt, c(.025, .975))) }
  r2 <- function(z) 1 - sum(z^2) / sum((y - mean(y))^2); c1 <- ci("noatt", "fig5"); c2 <- ci("fig5", "V05"); c3 <- ci("noatt", "V05")
  data.table(sizes = sizes, period = period, days = nrow(d), months = uniqueN(d$mon), R2_V05 = r2(E$V05), R2_fig5 = r2(E$fig5), R2_noatt = r2(E$noatt), R2_eq16 = r2(E$eq16),
             noatt_minus_fig5 = c1[1], lo1 = c1[2], hi1 = c1[3], fig5_minus_V05 = c2[1], lo2 = c2[2], hi2 = c2[3], noatt_minus_V05 = c3[1], lo3 = c3[2], hi3 = c3[3]) }
run <- function(P, sizes, AIR = air) { d <- daily(P, AIR); rbind(rbindlist(lapply(unique(per_new(d$day)), function(p) score(d[per_new(day) == p], sizes, p))),
  rbindlist(lapply(unique(per_old(d$day))[-1], function(p) score(d[per_old(day) == p], sizes, paste(p, "(earlier boundary)")))), score(d, sizes, "All days")) }
res <- rbind(run(A, "SMPS alone, 0.0166 to 0.604 um"), run(B, "SMPS below 0.453 um + FIDAS to 2.5 um"))
if (!is.null(airPA)) res <- rbind(res, run(A, "SMPS alone, PurpleAir weather", airPA))
options(width = 220); print(res[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
fwrite(res, "manchester_period_boundary.csv")

# day counts ---------------------------------------------------------------------------------------------------
C <- fread("manchester_composition_daily.csv"); C[, day := as.IDate(date)]; acsm <- C[!is.na(Org) & n_acsm_h >= 18]$day
h <- air[, .(time, pa = pa_med, ref, rh, temp)]; h <- h[complete.cases(h)]; h[, day := as.IDate(time)]
base <- h[, .(nh = .N, pa = mean(pa), ref = mean(ref)), by = day][nh >= 18]
hf <- merge(h, F1[n >= 45, .(time)], by = "time")[, .N, by = day][N >= 18]$day                       # FIDAS flag 1 in the same hours
hs <- merge(h, S1[n >= 9, .(time)], by = "time")[, .N, by = day][N >= 18]$day                       # SMPS in the same hours
cal <- fread("manchester_calibration_days.csv"); cal[, day := as.IDate(day)]; calS <- cal[nRs >= 18]$day
cnt <- data.table(set = c("PurpleAir, reference and weather, 18 h", "... and FIDAS sizes with flag 1, same hours (main analysis)", "... of those, with ACSM (18 h)",
  "PurpleAir, reference, weather and ACSM", "... and SMPS, 18 h (calibration, main version)", "... calibration days that are also FIDAS flag-1 days", "... calibration days without FIDAS flag-1 sizes"),
  days = c(nrow(base), length(hf), sum(hf %in% acsm), sum(base$day %in% acsm), length(calS), sum(calS %in% hf), sum(!calS %in% hf)))
print(cnt); fwrite(cnt, "manchester_day_counts.csv")
