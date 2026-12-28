# Two-by-two: attenuation below 0.30 um (default optical model, or none) x water uptake (none, or at the humidity where the PMS5003 detects particles).
# A: attenuation, no growth. B: no attenuation, no growth. C: attenuation, growth. D: no attenuation, growth.
# Laser humidity: outdoor temperature + 4.8 C (3.2 C as sensitivity) with the dew point kept (Ouimette 2026, Sensors 26, 7353).
# Run from this folder after manchester_followup_checks.R: Rscript manchester_attenuation_and_growth.R
# Reads the hourly tables, manchester_composition_daily.csv, manchester_pa_weather.csv and intermediate/mie_response.RData.
# Writes manchester_attenuation_and_growth.csv. Two 95% intervals for every difference, from the same 2,000 resamples of weeks. *_refit_lo and *_refit_hi: the four models fitted again in every resample; the paper uses these.
#   *_fixed_lo and *_fixed_hi: predictions of the excluded months kept fixed; narrower, for comparison. See ../R/refitted_rmse.R.
source("../R/refitted_rmse.R")
source("manchester_shared_composition.R")   # data, optics, mapfor(), sigrow(), lomo()
kmed <- median(K$kappa); cat("fixed kappa", round(kmed, 3), "\n"); mA <- complex(real = 1.52, imaginary = .002)
es <- function(t) 6.112 * exp(17.62 * t / (243.12 + t))                                   # Magnus, hPa, t in C
gfun <- function(rh) { aw <- pmin(pmax(rh, 0) / 100, .95); round((1 + kmed * aw / (1 - aw))^(1 / 3), 2) }
per <- function(d) fifelse(d <= as.IDate("2020-08-31"), "to 31 Aug 2020", fifelse(d <= as.IDate("2021-08-23"), "1 Sep 2020 to 23 Aug 2021", "from 24 Aug 2021"))
pw <- if (file.exists("manchester_pa_weather.csv")) rd("manchester_pa_weather.csv") else rd("../london/manchester_pa_weather.csv")
# humidity used for growth, by version (NA = not available for that hour)
rhver <- function(Hc) list(none = NULL,
  out4.8 = Hc$rh * es(Hc$temp) / es(Hc$temp + 4.8), out3.2 = Hc$rh * es(Hc$temp) / es(Hc$temp + 3.2),
  pa_rh = Hc$pa_rh,                                                                          # the PurpleAir's own reading taken as the humidity in the housing
  pa_dew4.8 = Hc$pa_rh * es(Hc$pa_temp) / es(Hc$temp + 4.8))                                 # dew point from the PurpleAir's sensor, laser at outdoor + 4.8 C
# hourly signals: with attenuation (T5 = S x P) and without (S alone), for each growth version
signals <- function(Hc, X, D, keep) { Hc <- merge(Hc, pw, by = "time", all.x = TRUE, sort = FALSE); R <- rhver(Hc)
  for (v in names(R)) { g <- if (is.null(R[[v]])) rep(1, nrow(Hc)) else gfun(R[[v]]); sa <- s0 <- rep(NA_real_, nrow(Hc))
    for (g0 in sort(unique(g[!is.na(g)]))) { j <- which(g == g0); w <- 1 / g0^3; Dw <- D * g0; q <- qsca(Dw, mA * w + 1.33 * (1 - w)) * pi / 4 * Dw^2
      sa[j] <- as.vector(X[j, keep, drop = FALSE] %*% (q * T5(Dw))[keep]); s0[j] <- as.vector(X[j, keep, drop = FALSE] %*% (q * Sf(Dw))[keep]) }
    Hc[[paste0("att_", v)]] <- sa; Hc[[paste0("noatt_", v)]] <- s0; Hc[[paste0("gf_", v)]] <- g }
  setDT(Hc); Hc }
dayagg <- function(Hc, vars) { d <- Hc[complete.cases(Hc[, ..vars]), c(.(nh = .N), lapply(.SD, mean)), by = day, .SDcols = vars][nh >= 18]
  d[, `:=`(mon = format(day, "%Y-%m"), wk = as.integer(floor((as.integer(day) - 4) / 7)), rh2 = rh^2, pa_rh2 = if ("pa_rh" %in% vars) pa_rh^2 else NA)]; setorder(d, day); d[] }
two_by_two <- function(Hc, lab, v, pred) { vars <- c("pa", "rh", "temp", if (pred == "PurpleAir") c("pa_rh", "pa_temp"), "att_none", "noatt_none", paste0(c("att_", "noatt_", "gf_"), v))
  d <- dayagg(Hc, vars); y <- log(d$pa); xs <- if (pred == "PurpleAir") c("pa_rh", "pa_rh2", "pa_temp") else met
  E <- sapply(c(A = "att_none", B = "noatt_none", C = paste0("att_", v), D = paste0("noatt_", v)), function(s) { x <- copy(d); x[, q := log(get(s))]; lomo(x, y, c("q", xs)) })
  S4 <- c(A = "att_none", B = "noatt_none", C = paste0("att_", v), D = paste0("noatt_", v)); Q <- log(as.matrix(d[, ..S4])); colnames(Q) <- names(S4)
  R <- refitted_rmse(cbind(1, as.matrix(d[, ..xs])), Q, y, d$mon, d$wk, week_draws(d$wk, 2000, 1)); r0 <- apply(E, 2, rm); stopifnot(abs(R$est - r0) < 1e-9)
  f <- list(B_minus_A = function(r) r["B"] - r["A"], C_minus_A = function(r) r["C"] - r["A"], D_minus_B = function(r) r["D"] - r["B"], D_minus_C = function(r) r["D"] - r["C"], interaction = function(r) (r["D"] - r["C"]) - (r["B"] - r["A"]))
  bt <- lapply(R[c("refit", "fixed")], function(M) apply(M, 1, function(r) vapply(f, function(g) unname(g(r)), 0)))
  out <- data.table(sizes = lab, predictors = pred, growth_humidity = v, days = nrow(d), months = uniqueN(d$mon), median_hourly_gf = median(Hc[day %in% d$day][[paste0("gf_", v)]], na.rm = TRUE))
  for (m in colnames(E)) { out[[paste0("R2_", m)]] <- r2(E[, m], y); out[[paste0("RMSE_", m)]] <- r0[[m]] }
  for (i in seq_along(f)) { out[[names(f)[i]]] <- f[[i]](r0); for (k in names(bt)) out[, (paste0(names(f)[i], "_", k, c("_lo", "_hi"))) := as.list(q95r(bt[[k]][i, ]))] }
  out[, resamples_not_fitted := R$failed]; out }
runset <- function(Hc, lab) rbind(two_by_two(Hc, lab, "out4.8", "outdoor"), two_by_two(Hc, lab, "out3.2", "outdoor"),
  two_by_two(Hc, lab, "pa_rh", "PurpleAir"), two_by_two(Hc, lab, "pa_dew4.8", "PurpleAir"), two_by_two(Hc, lab, "out4.8", "PurpleAir"))
DA2 <- mapfor(1.52, .002)(D0); XH <- XF[H$row, , drop = FALSE]
HF <- signals(copy(H), XH, DA2, DA2 < 2.5); HR <- signals(copy(H), XH, D0, D0 < 2.5)
S1 <- rd("smps_hourly.csv.gz"); sc <- grep("^d[0-9]", names(S1), value = TRUE); Ds <- as.numeric(sub("d", "", sc)) / 1000; XS <- as.matrix(S1[, ..sc]) / 64
HS <- merge(air[, .(time, pa = pa_med, ref, rh, temp)], S1[n >= 9, .(time)], by = "time"); HS <- HS[complete.cases(HS)]; HS[, day := as.IDate(time)]
HS <- signals(HS, XS[match(HS$time, S1$time), , drop = FALSE], Ds, Ds >= .0166 & Ds <= .604)
cat("PurpleAir temperature minus outdoor temperature, hourly median:", round(median(HF$pa_temp - HF$temp, na.rm = TRUE), 2), "C; PurpleAir RH minus outdoor RH:", round(median(HF$pa_rh - HF$rh, na.rm = TRUE), 1), "points\n")
res <- rbind(runset(HF, "FIDAS converted to 1.52"), runset(HR, "FIDAS as reported"), rbindlist(lapply(unique(per(HS$day)), function(p) runset(HS[per(day) == p], paste("SMPS alone,", p)))))
options(width = 250); print(res[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)]); fwrite(res, "manchester_attenuation_and_growth.csv")
