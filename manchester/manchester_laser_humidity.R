# Water-uptake model with the humidity where the PMS5003 detects particles (Ouimette 2026, Sensors 26, 7353):
# air at the laser 4.8 C warmer than outside in still air (3.2 C with a fan), dew point unchanged.
# Run from this folder after manchester_followup_checks.R: Rscript manchester_laser_humidity.R
# Reads the hourly tables, manchester_composition_daily.csv and intermediate/mie_response.RData.
# Writes manchester_laser_humidity.csv
source("manchester_shared_composition.R")   # data, optics, mapfor(), sigrow(), lomo()
kmed <- median(K$kappa); cat("fixed kappa", round(kmed, 3), "\n")
es <- function(t) 6.112 * exp(17.62 * t / (243.12 + t))                       # Magnus, hPa, t in C
rh_at <- function(rh, t, dT) pmin(rh * es(t) / es(t + dT), 100)               # same dew point, warmer air
gfun <- function(rh) { aw <- pmin(rh / 100, .95); round((1 + kmed * aw / (1 - aw))^(1 / 3), 2) }
vers <- c(none = NA, outdoor = 0, laser_4.8 = 4.8, laser_3.2 = 3.2); mA <- complex(real = 1.52, imaginary = .002)
per <- function(d) fifelse(d <= as.IDate("2020-08-31"), "to 31 Aug 2020", fifelse(d <= as.IDate("2021-08-23"), "1 Sep 2020 to 23 Aug 2021", "from 24 Aug 2021"))
dayagg <- function(Hc, vars) { d <- Hc[, c(.(nh = .N), lapply(.SD, mean)), by = day, .SDcols = vars][nh >= 18]; d[, `:=`(mon = format(day, "%Y-%m"), wk = as.integer(floor((as.integer(day) - 4) / 7)), rh2 = rh^2)]; setorder(d, day); d[] }
# generic: hourly signals for one size matrix X (rows = hours of Hc), dry diameters D
signals <- function(Hc, X, D, keep) { for (v in names(vers)) { g <- if (is.na(vers[[v]])) rep(1, nrow(Hc)) else gfun(rh_at(Hc$rh, Hc$temp, vers[[v]])); Hc[[paste0("gf_", v)]] <- g
    s5 <- s16 <- numeric(nrow(Hc)); for (g0 in sort(unique(g))) { j <- which(g == g0); w <- 1 / g0^3; Dw <- D * g0; q <- qsca(Dw, mA * w + 1.33 * (1 - w)) * pi / 4 * Dw^2
      s5[j] <- as.vector(X[j, keep, drop = FALSE] %*% (q * T5(Dw))[keep]); s16[j] <- as.vector(X[j, keep, drop = FALSE] %*% (q * T16(Dw))[keep]) }
    Hc[[paste0("S5_", v)]] <- s5; Hc[[paste0("S16_", v)]] <- s16 }
  Hc$rhL <- rh_at(Hc$rh, Hc$temp, 4.8); setDT(Hc); Hc }
score <- function(d, lab) { y <- log(d$pa); vs <- c(outer(c("S5_", "S16_"), names(vers), paste0)); E <- sapply(vs, function(v) { x <- copy(d); x[, q := log(get(v))]; lomo(x, y, c("q", met)) })
  w <- wkdraw(d); ci <- function(a, b) { bt <- vapply(w, function(j) rm(E[j, a]) - rm(E[j, b]), 0); c(rm(E[, a]) - rm(E[, b]), quantile(bt, c(.025, .975))) }
  rbindlist(lapply(c("S5", "S16"), function(r) { f <- function(v) paste0(r, "_", v); c1 <- ci(f("laser_4.8"), f("outdoor")); c2 <- ci(f("laser_4.8"), f("none")); c3 <- ci(f("outdoor"), f("none")); c4 <- ci(f("laser_3.2"), f("outdoor"))
    data.table(sizes = lab, response = c(S5 = "Default optical model", S16 = "Equation 16-based")[[r]], days = nrow(d), months = uniqueN(d$mon),
      R2_none = r2(E[, f("none")], y), R2_outdoor = r2(E[, f("outdoor")], y), R2_laser_4.8 = r2(E[, f("laser_4.8")], y), R2_laser_3.2 = r2(E[, f("laser_3.2")], y),
      laser4.8_minus_outdoor = c1[1], lo1 = c1[2], hi1 = c1[3], laser4.8_minus_none = c2[1], lo2 = c2[2], hi2 = c2[3], outdoor_minus_none = c3[1], lo3 = c3[2], hi3 = c3[3], laser3.2_minus_outdoor = c4[1], lo4 = c4[2], hi4 = c4[3],
      median_gf_outdoor = median(d$gf_outdoor), median_gf_laser_4.8 = median(d$gf_laser_4.8), median_gf_laser_3.2 = median(d$gf_laser_3.2), median_rh_outdoor = median(d$rh), median_rh_laser_4.8 = median(d$rhL)) })) }
vars <- c("pa", "ref", "rh", "temp", "rhL", paste0("gf_", names(vers)), c(outer(c("S5_", "S16_"), names(vers), paste0)))
# (a) FIDAS sizes converted to index 1.52, the 815 days
DA2 <- mapfor(1.52, .002)(D0); HF <- signals(copy(H), XF[H$row, , drop = FALSE], DA2, DA2 < 2.5); dF <- dayagg(HF, vars); stopifnot(nrow(dF) == 815)
# (b) SMPS sizes alone, 0.0166 to 0.604 um
S1 <- rd("smps_hourly.csv.gz"); sc <- grep("^d[0-9]", names(S1), value = TRUE); Ds <- as.numeric(sub("d", "", sc)) / 1000; XS <- as.matrix(S1[, ..sc]) / 64
HS <- merge(air[, .(time, pa = pa_med, ref, rh, temp)], S1[n >= 9, .(time)], by = "time"); HS <- HS[complete.cases(HS)]; HS[, day := as.IDate(time)]
HS <- signals(HS, XS[match(HS$time, S1$time), , drop = FALSE], Ds, Ds >= .0166 & Ds <= .604); dS <- dayagg(HS, vars)
res <- rbind(score(dF, "FIDAS converted to 1.52, 815 days"), rbindlist(lapply(unique(per(dS$day)), function(p) score(dS[per(day) == p], paste("SMPS alone,", p)))))
# hourly medians of the growth factor (the daily values above are medians of daily means; the hourly distribution is skewed)
hm <- function(Hh, lab) Hh[day %in% (if (lab == "F") dF$day else dS$day), .(hours = .N, median_gf_outdoor_hourly = median(gf_outdoor), median_gf_laser_4.8_hourly = median(gf_laser_4.8), median_gf_laser_3.2_hourly = median(gf_laser_3.2), median_rh_outdoor_hourly = median(rh), median_rh_laser_4.8_hourly = median(rhL)), by = .(sizes = if (lab == "F") rep("FIDAS converted to 1.52, 815 days", length(day)) else paste("SMPS alone,", per(day)))]
res <- merge(res, rbind(hm(HF, "F"), hm(HS, "S")), by = "sizes", sort = FALSE)
options(width = 250); print(res[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)]); fwrite(res, "manchester_laser_humidity.csv")
