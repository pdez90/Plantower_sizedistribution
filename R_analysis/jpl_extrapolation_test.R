# Can sizes above 0.8 um be recovered from the sizes below it? Test at JPL: hide the GRIMM bins above
# 0.80 um, extend the rest with the shared lognormal function, and compare with what GRIMM measured.
# Also: do the extended sizes explain PurpleAir bias, or calibrate PurpleAir, better than the cut sizes?
# Run in the Plantower_size folder:  Rscript R_analysis/jpl_extrapolation_test.R
# "Global" settings come only from Wu and Boor (2021). "JPL-trained" ones use the other calendar months.

invisible(capture.output(suppressMessages(source("R_analysis/jpl_size_range_tests.R"))))
source("R_analysis/grimm_diameters.R")
LX <- new.env(); sys.source("wu_boor/lognormal_extrapolate.R", envir = LX)
RS <- new.env(); sys.source("ascent_purpleair/mechanism/scripts/response_shared.R", envir = RS)
set.seed(7)
fig5 <- function(d) RS$response_shared(d, "fig5")
month_of <- function(d) format(hour_date(if ("start" %in% names(d)) d$start else d$day * 24 + 8), "%Y-%m")

# ---- Counts per bin for each filter and each day, 0.25 to 2.5 um ------------------------

ok_g <- !is.na(gr$g_pm25)
mean_counts <- function(rows) colMeans(cf[rows, , drop = FALSE])
Nf <- t(vapply(filt2$start, function(s) mean_counts(which(ok_g & gr$hour >= s & gr$hour < s + 24)), numeric(ncol(cf))))
hrs <- split(match(both$hour, gr$hour), day_id(both$hour))
Nd <- t(vapply(as.character(daily2$day), function(k) mean_counts(hrs[[k]]), numeric(ncol(cf))))
stopifnot(!anyNA(Nf), !anyNA(Nd), ncol(cf) == 15)
data_sets <- list(`Filters, daily` = list(d = filt2, N = Nf), `GRIMM, daily` = list(d = daily2, N = Nd))

edges_native <- c(bin_lo[fine], 2.5)
edges_mie <- grimm_convert(edges_native, complex(real = 1.52, imaginary = .002))
SEEN <- 1:10; HID <- 11:15                                # 0.25 to 0.80 um seen, 0.80 to 2.5 um hidden

# ---- Volumes and size measures from a bins-by-day matrix --------------------------------

prepare <- function(N, e) {                              # keep only the part of the last bin below 2.5 um
  n <- length(e); keep <- min(1, log(2.5 / e[n - 1]) / log(e[n] / e[n - 1])); N[, n - 1] <- N[, n - 1] * keep; e[n] <- min(e[n], 2.5)
  lo <- e[-n]; hi <- e[-1]; list(N = N, lo = lo, hi = hi, V = sweep(N, 2, pi / 6 * LX$.cube(lo, hi), `*`))
}
bin_response <- function(lo, hi, f) mapply(function(a, b) {
  x <- exp(seq(log(a), log(b), length.out = 41)); x <- sqrt(x[-1] * x[-41]); sum(x^3 * f(x)) / sum(x^3) }, lo, hi)
median_size <- function(V, lo, hi) {
  cum <- t(apply(V, 1, cumsum)) / rowSums(V); i <- max.col(cum >= .5 - 1e-12, ties.method = "first"); r <- seq_len(nrow(V))
  b <- ifelse(i > 1, cum[cbind(r, pmax(i - 1, 1))], 0); lo[i] * (hi[i] / lo[i])^((.5 - b) / (cum[cbind(r, i)] - b))
}
above_1 <- function(V, lo, hi) {                         # splits a bin that straddles 1 um
  part <- mapply(function(a, b) if (b <= 1) 0 else if (a >= 1) 1 else (b^3 - 1) / (b^3 - a^3), lo, hi)
  as.vector(V %*% part) / rowSums(V)
}
summarise_V <- function(V, p, r) data.table(missing = rowSums(V[, HID]) / rowSums(V), above1 = above_1(V, p$lo, p$hi),
  median_nm = 1000 * median_size(V, p$lo, p$hi), response = as.vector(V %*% r) / rowSums(V))

# ---- Wu and Boor distributions in the same bins -----------------------------------------

wb_u <- fread("wu_boor/wu_boor_measures.csv")[use == "used"]; wb_m <- fread("wu_boor/wu_boor_modes.csv"); wb_m[sigma == 219, sigma := 2.19]
wb_density <- function(i, q, d) { m <- wb_m[id == i & quantity == q]; o <- numeric(length(d))
  for (k in seq_len(nrow(m))) o <- o + m$amount[k] * LX$.lnm(d * 1000, m$d_nm[k], m$sigma[k]); o }
wb_volume <- function(r, d) { if (r$table == 6) return(wb_density(r$id, "V", d))
  v <- if (r$table == 4) wb_density(r$id, "V", d) else wb_density(r$id, "M", d) / 1.65
  if (!is.na(r$lo1) && r$lo2 > 100) { s <- d < r$lo2 / 1000; v[s] <- (wb_density(r$id, "N", d) * pi / 6 * d^3)[s] }; v }
wb_bins <- function(lo, hi) t(vapply(seq_len(nrow(wb_u)), function(j) mapply(function(a, b) {
  x <- exp(seq(log(a), log(b), length.out = 21)); x <- sqrt(x[-1] * x[-21]); mean(wb_volume(wb_u[j], x)) * log(b / a) }, lo, hi), numeric(length(lo))))
wb_w <- 1 / as.numeric(table(wb_u$city)[wb_u$city])       # each city counts once
w_median <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
logit <- function(p) qlogis(pmin(pmax(p, .001), .999))

# ---- All methods: each returns volume in the five hidden bins ---------------------------

extend <- function(N, p, method, prior = LX$WB_PRIOR) {
  x <- LX$extend_many(N, p$lo, p$hi, method = method, from = p$lo[1], cut = p$hi[10], top = 2.5, prior = prior, out = c(p$hi[10], p$hi[HID]))
  list(V = as.matrix(x[, grep("^vol_", names(x))]), r2 = x$r2, ok = x$ok, missing = x$missing)
}
rescale <- function(b, y, w = rep(1, length(y))) { f <- lm(logit(y) ~ logit(b), weights = w); function(z) plogis(coef(f)[1] + coef(f)[2] * logit(z)) }
shape_of <- function(H, w) { s <- apply(H / rowSums(H), 2, w_median, w = w); s / sum(s) }
fill <- function(Vobs, miss, shape) outer(Vobs * miss / (1 - miss), shape)

run_all <- function(N, d, e, wbN, prior_k = c(.35, .75)) {
  p <- prepare(N, e); V <- p$V; Vo <- rowSums(V[, SEEN]); last <- rowSums(V[, 9:10]); true <- rowSums(V[, HID]) / rowSums(V)
  out <- list(); q <- list()
  out[["A. No extension"]] <- matrix(0, nrow(V), 5)
  for (m in c("B1", "B2")) { x <- extend(p$N, p, m); q[[m]] <- x; out[[c(B1 = "B1. One mode", B2 = "B2. Two modes")[[m]]]] <- x$V }
  out[["C. Assumed coarse mode, global"]] <- extend(p$N, p, "C", G$prior)$V
  out[["C. k = 0.5 from 0.056 um"]] <- extend(p$N, p, "C")$V
  out[["Typical share, global"]] <- fill(Vo, rep(G$miss, length(Vo)), G$shape)
  out[["Last bins scaled, global"]] <- outer(last * G$last, G$shape)
  out[["B1 rescaled, global"]] <- fill(Vo, G$b1(q$B1$missing), G$shape)
  mo <- month_of(d); J <- lapply(1:3, function(i) matrix(NA_real_, nrow(V), 5))
  for (k in unique(mo)) { t <- mo == k; H <- V[!t, HID]; s <- shape_of(H, rep(1, nrow(H)))
    J[[1]][t, ] <- fill(Vo[t], rep(median(true[!t]), sum(t)), s)
    J[[2]][t, ] <- outer(last[t] * median(rowSums(H) / last[!t]), s)
    J[[3]][t, ] <- fill(Vo[t], rescale(q$B1$missing[!t], true[!t])(q$B1$missing[t]), s) }
  out[["Typical share, JPL-trained"]] <- J[[1]]; out[["Last bins scaled, JPL-trained"]] <- J[[2]]; out[["B1 rescaled, JPL-trained"]] <- J[[3]]
  list(p = p, hidden = out, fits = q)
}
# Global settings for one set of bin edges, chosen with no JPL data
global_settings <- function(e) {
  e[16] <- min(e[16], 2.5); lo <- e[-16]; hi <- e[-1]; V <- wb_bins(lo, hi); N <- sweep(V, 2, pi / 6 * LX$.cube(lo, hi), `/`); p <- list(lo = lo, hi = hi)
  true <- rowSums(V[, HID]) / rowSums(V); g <- CJ(sigma_max = c(1.5, 1.7, 2, 2.5), k = c(0, .1, .2, .35, .5, .75, 1, 1.5), Dc = c(2, 3.5))
  g[, err := vapply(seq_len(.N), function(i) weighted.mean(abs(extend(N, p, "C", list(sigma_max = sigma_max[i], k = k[i], Dc = Dc[i], sigma_c = 2))$missing - true), wb_w), 0)]
  b <- g[which.min(err)]; b1 <- extend(N, p, "B1")$missing
  list(prior = list(sigma_max = b$sigma_max, k = b$k, Dc = b$Dc, sigma_c = 2), err = b$err, miss = w_median(true, wb_w), shape = shape_of(V[, HID], wb_w),
       last = w_median(rowSums(V[, HID]) / rowSums(V[, 9:10]), wb_w), b1 = rescale(b1, true, wb_w))
}

# ---- Scores -----------------------------------------------------------------------------

week_boot <- function(x, week, B = N_boot) { w <- split(x, week); s <- vapply(w, sum, 0); n <- lengths(w)
  quantile(replicate(B, { i <- sample(length(w), replace = TRUE); sum(s[i]) / sum(n[i]) }), c(.025, .975), names = FALSE) }
N_boot <- 2000
month_pred <- function(d, y, X) { m <- month_of(d); o <- numeric(nrow(d)); for (k in unique(m)) { t <- m == k; o[t] <- X[t, , drop = FALSE] %*% .lm.fit(X[!t, , drop = FALSE], d[[y]][!t])$coefficients }; o }

recover <- bias <- calib <- fitq <- list(); points <- list(); glob <- list()
for (sc in c("As reported", "Converted (1.52+0.002i)")) {
  e <- if (sc == "As reported") edges_native else edges_mie; G <- global_settings(e)
  glob[[sc]] <- data.table(diameters = sc, sigma_max = G$prior$sigma_max, k = G$prior$k, Dc = G$prior$Dc, city_error = 100 * G$err, typical_missing = 100 * G$miss, last_bins_factor = G$last)
  for (s in names(data_sets)) {
    d <- copy(data_sets[[s]]$d); R <- run_all(data_sets[[s]]$N, d, e); p <- R$p; r <- bin_response(p$lo, p$hi, fig5)
    TR <- summarise_V(p$V, p, r); E <- lapply(R$hidden, function(h) { V <- p$V; V[, HID] <- h; summarise_V(V, p, r) }); bench <- E[["Typical share, JPL-trained"]]
    for (m in c("B1", "B2")) { f <- R$fits[[m]]; off <- abs(f$missing - TR$missing) > .1
      fitq[[length(fitq) + 1]] <- data.table(diameters = sc, data = s, method = m, days = nrow(d), ok = sum(f$ok), r2_above_.95 = sum(f$r2 > .95, na.rm = TRUE), of_those_off_by_10 = sum(off & f$r2 > .95, na.rm = TRUE)) }
    for (nm in names(E)) { x <- E[[nm]]; er <- 100 * abs(x$missing - TR$missing); dif <- er - 100 * abs(bench$missing - TR$missing); q <- week_boot(dif, d$week); cr <- function(a, b) if (sd(a) > 1e-9) cor(a, b) else NA_real_
      recover[[length(recover) + 1]] <- data.table(diameters = sc, data = s, method = nm, true_median = 100 * median(TR$missing), est_median = 100 * median(x$missing), mean_error = mean(er), minus_typical = mean(dif), lo = q[1], hi = q[2],
        off_by_10 = 100 * mean(er > 10), r_missing = cr(x$missing, TR$missing), error_above1 = 100 * mean(abs(x$above1 - TR$above1)), r_above1 = cr(x$above1, TR$above1),
        error_median_nm = mean(abs(x$median_nm - TR$median_nm)), r_median_nm = cr(x$median_nm, TR$median_nm), error_response_pct = 100 * mean(abs(x$response / TR$response - 1)), r_response = cr(x$response, TR$response)) }
    if (sc == "As reported" || s == "GRIMM, daily") points[[length(points) + 1]] <- rbindlist(lapply(names(E), function(nm) data.table(diameters = sc, data = s, method = nm, true = TR$missing, est = E[[nm]]$missing)))
    A <- c(E, list(`Measured to 2.5 um` = TR)); d[, cutv := A[[1]]$response]; d[, truev := TR$response]
    for (nm in names(A)) { d[, z := A[[nm]]$response]; d[, z1 := A[[nm]]$above1]
      for (y in c("ratio", "diff")) { ci <- r2_ci(d, y, "z", B = N); g <- compare(d, y, "cutv", "z"); h <- compare(d, y, "truev", "z")
        bias[[length(bias) + 1]] <- data.table(diameters = sc, data = s, bias = y, method = nm, R2 = ci$R2, lo = ci$lo, hi = ci$hi, sign = ci$slope_sign, minus_cut = g$change, cut_lo = g$lo, cut_hi = g$hi,
          minus_measured = h$change, meas_lo = h$lo, meas_hi = h$hi, month_out = month_out(d, y, "z"), R2_above1 = if (sd(d$z1) > 1e-9) fit_r2(design(d, "z1"), d[[y]]) else NA_real_) } }
    X0 <- cbind(1, d$pa, d$pa_rh); e0 <- abs(month_pred(d, "ref", X0) - d$ref); xr <- function(v) cbind(X0, d$pa * (v - mean(v)))
    eA <- abs(month_pred(d, "ref", xr(A[[1]]$response)) - d$ref)
    calib[[length(calib) + 1]] <- rbind(data.table(diameters = sc, data = s, method = "PurpleAir + RH only", MAE = mean(e0)), rbindlist(lapply(names(A), function(nm) {
      e1 <- abs(month_pred(d, "ref", xr(A[[nm]]$response)) - d$ref); q <- week_boot(e1 - e0, d$week); q2 <- week_boot(e1 - eA, d$week)
      data.table(diameters = sc, data = s, method = nm, MAE = mean(e1), minus_no_size = mean(e1 - e0), lo = q[1], hi = q[2], minus_cut = mean(e1 - eA), cut_lo = q2[1], cut_hi = q2[2]) })), fill = TRUE)
  }
}

# ---- Response versions: does JPL rank them as ASCENT does? ------------------------------

vers <- rbindlist(lapply(c("As reported", "Converted (1.52+0.002i)"), function(sc) rbindlist(lapply(names(data_sets), function(s) rbindlist(lapply(c("fig5", "none", "fig7", "fig7_published"), function(v) {
  p <- prepare(data_sets[[s]]$N, if (sc == "As reported") edges_native else edges_mie); r <- bin_response(p$lo, p$hi, function(x) RS$response_shared(x, v)); d <- copy(data_sets[[s]]$d)
  d[, a := as.vector(p$V %*% r) / rowSums(p$V)]; d[, b := as.vector(p$V[, SEEN] %*% r[SEEN]) / rowSums(p$V[, SEEN])]
  rbindlist(lapply(c("ratio", "diff"), function(y) { x <- r2_ci(d, y, "a", B = N); z <- r2_ci(d, y, "b", B = N)
    data.table(diameters = sc, data = s, bias = y, version = v, full = x$R2, lo = x$lo, hi = x$hi, cut = z$R2, cut_lo = z$lo, cut_hi = z$hi, sign_cut = z$slope_sign) })) }))))))

# ---- Save and print ---------------------------------------------------------------------

out <- list(global_settings = rbindlist(glob), recovery = rbindlist(recover), fit_quality = rbindlist(fitq), bias = rbindlist(bias), calibration = rbindlist(calib), versions = vers)
options(width = 260, datatable.print.class = FALSE)
for (nm in names(out)) { fwrite(out[[nm]], sprintf("R_analysis/jpl_extrapolation_%s.csv", nm)); cat("\n", nm, "\n", sep = ""); show(out[[nm]]) }

# ---- Figure -----------------------------------------------------------------------------

short <- c(`B1. One mode` = "One mode", `B2. Two modes` = "Two modes", `C. Assumed coarse mode, global` = "Assumed coarse mode", `Last bins scaled, global` = "Last bins scaled")
pt <- rbindlist(points)[diameters == "As reported" & data == "GRIMM, daily" & method %in% names(short)][, method := factor(short[method], levels = short)]
f1 <- ggplot(pt, aes(100 * true, 100 * est)) + geom_abline(colour = "grey50", linetype = 2, linewidth = 0.4) + geom_point(size = 0.5, alpha = 0.35, colour = blue) +
  facet_wrap(~method, nrow = 1) + coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
  labs(x = "Measured volume above 0.80 \u00b5m (%)", y = "Estimated from\nsmaller sizes (%)")
lev <- c("A. No extension", names(short), "Measured to 2.5 um")
b <- out$bias[bias == "ratio" & method %in% lev][, `:=`(method = factor(c("No extension", short, "Measured to 2.5 \u00b5m")[match(method, lev)], levels = rev(c("No extension", short, "Measured to 2.5 \u00b5m"))),
  data = factor(data, levels = names(data_sets), labels = c("Filter reference", "GRIMM reference")))]
f2 <- ggplot(b, aes(R2, method, colour = diameters, shape = diameters)) + geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(0.5), size = 0.3) + facet_wrap(~data) +
  scale_colour_manual(values = c(orange, blue)) + xlim(0, 1) + labs(x = expression(R^2 * " for PurpleAir / reference"), y = NULL, colour = "GRIMM diameters", shape = "GRIMM diameters") + theme(legend.position = "bottom")
ggsave("R_analysis/jpl_extrapolation_test.png", f1 / f2 + plot_layout(heights = c(1, 1.3)) + plot_annotation(tag_levels = "a"), width = 7.2, height = 5.6, dpi = 300, bg = "white")
cat("\nWrote 6 CSV files and jpl_extrapolation_test.png to R_analysis\n")
