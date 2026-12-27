# JPL follow-up tests: (1) cut the size range to match ASCENT's SMPS, (2) separate the
# predicted response from the share of mass above 1 um, (3) repeat without a ratio outcome.
#
# Run from the Terminal, in the Plantower_size folder:
#   Rscript R_analysis/jpl_size_range_tests.R
#
# It first runs jpl_bias_analysis.R, which loads the data and defines the size measures.

invisible(capture.output(suppressMessages(source("R_analysis/jpl_bias_analysis.R"))))
set.seed(2)
N <- 2000  # bootstrap resamples of whole weeks

source("R_analysis/pms5003_response.R")

# ---- 0. Check the response against the paper --------------------------------------------

amb  <- pms_model()                                    # 1.52 + 0.002i
sulf <- pms_model(complex(real = 1.51, imaginary = 0)) # Fig. 5: dry ammonium sulfate, 1.7 g/cm3
tab1 <- data.frame(D = c(.4, .7, 1, 2, 10), table1 = c(.724, .340, .135, .047, .010))
tab1$eq16_log10 <- eff_eq16(tab1$D); tab1$eq16_ln <- exp(-3.22 * log(tab1$D / .3))
tab1$rebuilt_model <- amb$sized_fraction(tab1$D)
fig5 <- transform(FIG5, eq16 = sulf$scattering(D) / 1.7 * eff_eq16(D),
                  table1_rolloff = sulf$scattering(D) / 1.7 * eff_table1(D) * det_fig5(D),
                  rebuilt = sulf$scattering(D) / 1.7 * amb$sized_fraction(D) * (D >= .3))
curves <- list(
  v1_eq16      = function(d) amb$scattering(d) * eff_eq16(d),
  v1_table1    = function(d) amb$scattering(d) * eff_table1(d),
  v2_eq16_fig7 = function(d) amb$scattering(d) * eff_eq16(d) * det_fig7(d),
  v2_fig5      = function(d) amb$scattering(d) * eff_table1(d) * det_fig5(d),
  v3_redistributed = function(d) amb$apparent_mass(d) * det_fig5(d),
  v3_raw_pulses    = function(d) amb$pulse_mass(d),
  ideal_scattering = function(d) amb$scattering(d))

# ---- Size measures for a restricted range -----------------------------------------------

# Bin weights counting only the part of each bin between lo_cut and hi_cut (even in log d)
cut_weights <- function(f, hi_cut, lo_cut = 0) {
  per_bin(function(d) if (d < hi_cut && d >= lo_cut) f(d) else 0)
}
pms      <- function(d) scatter(d) * sizing_eff(d)
pms_lim  <- function(d) pms(d) * detect_eff(d)
volume   <- function(d) pi / 6 * d^3
full_vol <- as.vector(cf %*% cut_weights(volume, Inf))
cuts <- c(full = 2.5, `1` = 1, `0.81` = 0.81, `0.6` = 0.6)
for (u in names(cuts)) {
  hi <- if (u == "full") Inf else cuts[[u]]
  v  <- as.vector(cf %*% cut_weights(volume, hi))
  gr[, paste0("pred_", u)    := as.vector(cf %*% cut_weights(pms, hi)) / v]      # as at ASCENT
  gr[, paste0("predlim_", u) := as.vector(cf %*% cut_weights(pms_lim, hi)) / v]
  gr[, paste0("smd_", u) := 1000 * 6 / pi * v / as.vector(cf %*% cut_weights(function(d) d^2, hi))]
  # same signal, but per unit of ALL volume up to 2.5 um: shows what knowing the missing mass adds
  gr[, paste0("predall_", u) := as.vector(cf %*% cut_weights(pms, hi)) / full_vol]
}
for (nm in names(curves)) for (u in c("full", "0.81")) {
  hi <- if (u == "full") Inf else cuts[[u]]
  gr[, paste(nm, u, sep = "_") := as.vector(cf %*% cut_weights(function(d) volume(d) * curves[[nm]](d), hi)) /
       as.vector(cf %*% cut_weights(volume, hi))]
}
gr[, share_vol_gt1 := 1 - as.vector(cf %*% cut_weights(volume, 1)) / full_vol]
new_vars <- c(outer(c("pred_", "predlim_", "smd_", "predall_"), names(cuts), paste0), "share_vol_gt1",
              c(outer(names(curves), c("full", "0.81"), paste, sep = "_")))
stopifnot(isTRUE(all.equal(gr$pred_full, gr$pred)))

# ---- Attach to the same hours, days and filters as before -------------------------------

g_new <- gr[!is.na(g_pm25), c("hour", new_vars), with = FALSE]
hourly2 <- merge(hourly, g_new, by = "hour")
b2 <- merge(both[, .(hour)], g_new, by = "hour")
d2 <- b2[, lapply(.SD, mean), by = .(day = day_id(hour)), .SDcols = new_vars]
daily2 <- merge(daily, d2, by = "day")
f2 <- rbindlist(lapply(filters$start, function(s)
  g_new[hour >= s & hour < s + 24, lapply(.SD, mean), .SDcols = new_vars]))
filt2 <- cbind(filters, f2)
stopifnot(nrow(hourly2) == nrow(hourly), nrow(daily2) == nrow(daily), !anyNA(filt2$pred_full))
sets <- list(`Filters, daily` = filt2, `GRIMM, daily` = daily2)

# ---- Fast fits, paired week bootstrap, left-out months ----------------------------------

fit_r2 <- function(X, y) { e <- .lm.fit(X, y)$residuals; 1 - sum(e^2) / sum((y - mean(y))^2) }
design <- function(d, xs) cbind(1, as.matrix(as.data.frame(d)[, xs, drop = FALSE]))
week_rows <- function(d) split(seq_len(nrow(d)), d$week)

# R2 of models a and b, and the difference b - a, resampling the same weeks for both
compare <- function(d, y, a, b, B = N) {
  Y <- d[[y]]; Xa <- design(d, a); Xb <- design(d, b); w <- week_rows(d)
  boot <- replicate(B, {
    i <- unlist(w[sample(length(w), replace = TRUE)], use.names = FALSE)
    fit_r2(Xb[i, , drop = FALSE], Y[i]) - fit_r2(Xa[i, , drop = FALSE], Y[i])
  })
  q <- quantile(boot, c(.025, .975), names = FALSE)
  ra <- fit_r2(Xa, Y); rb <- fit_r2(Xb, Y)
  data.table(R2_a = ra, R2_b = rb, change = rb - ra, lo = q[1], hi = q[2])
}
# Predictive R2 with each calendar month left out in turn
month_out <- function(d, y, xs) {
  hour <- if ("start" %in% names(d)) d$start else d$day * 24 + 8
  m <- format(hour_date(hour), "%Y-%m"); Y <- d[[y]]; X <- design(d, xs)
  sse <- sst <- 0
  for (k in unique(m)) {
    t <- m == k; co <- .lm.fit(X[!t, , drop = FALSE], Y[!t])$coefficients
    sse <- sse + sum((Y[t] - X[t, , drop = FALSE] %*% co)^2)
    sst <- sst + sum((Y[t] - mean(Y[!t]))^2)
  }
  1 - sse / sst
}

# ---- 1. Truncation ----------------------------------------------------------------------

kinds <- c(pred_ = "Predicted response", predlim_ = "Predicted, detection limit",
           smd_ = "Sauter diameter", predall_ = "Signal below cut / all volume to 2.5 um")
trunc_tab <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(c("ratio", "diff"), function(y)
  rbindlist(lapply(names(kinds), function(k) rbindlist(lapply(names(cuts), function(u) {
    d <- sets[[s]]; x <- paste0(k, u)
    ci <- r2_ci(d, y, x, B = N)
    cmp <- if (u == "full") data.table(change = 0, lo = NA_real_, hi = NA_real_) else
      compare(d, y, paste0(k, "full"), x)[, .(change, lo, hi)]
    data.table(data = s, bias = y, measure = kinds[[k]], upper_um = if (u == "full") 2.5 else cuts[[u]],
               n = ci$n, R2 = ci$R2, R2_lo = ci$lo, R2_hi = ci$hi, sign = ci$slope_sign,
               change_vs_full = cmp$change, change_lo = cmp$lo, change_hi = cmp$hi,
               month_out_R2 = month_out(d, y, x))
  }))))))))

# Lower end too: fall 2022, SEMS from 0.1 um + GRIMM, hourly values
ig <- match(fall$hour, gr$hour); is <- match(fall$hour, sems_fall$hour)
stitch_pred <- function(hi) {
  k <- sems_fall$d >= 0.1 & sems_fall$d < 0.25; dk <- sems_fall$d[k]; ns <- sems_fall$n[is, k]
  num <- ns %*% vapply(dk, pms_lim, 0) + cf[ig, ] %*% cut_weights(pms_lim, hi)
  den <- ns %*% volume(dk) + cf[ig, ] %*% cut_weights(volume, hi)
  as.vector(num / den)
}
fl <- copy(fall)
for (u in names(cuts)) {
  hi <- if (u == "full") Inf else cuts[[u]]
  fl[, paste0("st_", u) := stitch_pred(hi)]
  fl[, paste0("gr_", u) := gr[[paste0("predlim_", u)]][ig]]
}
fall_tab <- rbindlist(lapply(names(cuts), function(u) rbindlist(lapply(c("gr_", "st_"), function(k) {
  cbind(data.table(range = paste0(if (k == "st_") "0.1" else "0.25", " to ", if (u == "full") 2.5 else u, " um")),
        r2_ci(fl, "ratio", paste0(k, u), B = N))
}))))

# ---- 2. Predicted response against the share of mass above 1 um -------------------------

pairs <- list(
  c("share_gt1", "pred", "Adds predicted response to share"),
  c("pred", "share_gt1", "Adds share to predicted response"),
  c("share_gt1", "pred_1", "Adds response of sizes below 1 um to share"),
  c("share_gt1", "predlim_1", "Adds response below 1 um, detection limit, to share"))
base_vars <- c("pa_rh", "ref")
nested <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(c("ratio", "diff"), function(y)
  rbindlist(lapply(pairs, function(p) rbindlist(lapply(c(FALSE, TRUE), function(adj) {
    d <- sets[[s]]; a <- c(if (adj) base_vars, p[1]); b <- c(a, p[2])
    cbind(data.table(data = s, bias = y, test = p[3], with_rh_pm = adj), compare(d, y, a, b),
          month_out_a = month_out(d, y, a), month_out_b = month_out(d, y, b))
  }))))))))

rivals <- c("smd", "mmd", "share_gt1", "pred_0.81")
head_to_head <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(rivals, function(r)
  cbind(data.table(data = s, comparison = paste("Predicted response minus", r)),
        compare(sets[[s]], "ratio", r, "pred"))))))

# ---- 3. PurpleAir PM2.5 as the outcome --------------------------------------------------
# PA = a + b ref + c RH + d (ref x size measure). Size measures are centred first.

direct <- rbindlist(lapply(names(sets), function(s) {
  d <- copy(sets[[s]])
  xs <- c("smd", "mmd", "share_gt1", "pred", "pred_0.81", "pred_1", "predlim_full", "predlim_0.81")
  for (x in xs) d[, paste0("ref_x_", x) := ref * (get(x) - mean(get(x)))]
  base <- c("ref", "pa_rh")
  one <- function(extra, label) {
    m <- c(base, extra)
    e <- .lm.fit(design(d, m), d$pa)$residuals
    cbind(data.table(data = s, added = label), compare(d, "pa", base, m),
          rmse = sqrt(mean(e^2)), month_out = month_out(d, "pa", m))
  }
  rbind(rbindlist(lapply(xs, function(x) one(paste0("ref_x_", x), x))),
        one(c("ref_x_share_gt1", "ref_x_pred"), "share_gt1 + pred"),
        data.table(data = s, added = "nothing (ref + RH)", R2_a = fit_r2(design(d, base), d$pa),
                   month_out = month_out(d, "pa", base)), fill = TRUE)
}))

# ---- 4. Which definition of the response? -----------------------------------------------

defs <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(c("full", "0.81"), function(u)
  rbindlist(lapply(names(curves), function(nm) {
    d <- sets[[s]]; x <- paste(nm, u, sep = "_")
    a <- r2_ci(d, "ratio", x, B = N); b <- r2_ci(d, "diff", x, B = N)
    data.table(data = s, version = nm, upper = u, R2_ratio = a$R2, lo = a$lo, hi = a$hi, sign = a$slope_sign,
               month_out_ratio = month_out(d, "ratio", x), R2_diff = b$R2, r_with_v1 = cor(d[[x]], d[[paste0("v1_eq16_", u)]]))
  }))))))

# ---- Save and print ---------------------------------------------------------------------

fwrite(trunc_tab, "R_analysis/jpl_truncation.csv")
fwrite(fall_tab, "R_analysis/jpl_truncation_fall2022_stitched.csv")
fwrite(nested, "R_analysis/jpl_response_vs_share.csv")
fwrite(head_to_head, "R_analysis/jpl_head_to_head.csv")
fwrite(defs, "R_analysis/jpl_response_definitions.csv")
fwrite(fig5, "R_analysis/jpl_figure5_check.csv")
fwrite(direct, "R_analysis/jpl_purpleair_outcome.csv")
show <- function(x) print(x[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)], nrows = 200)
options(width = 220)
cat("\nShare of GRIMM volume above each cut, median over filter days:",
    paste(names(cuts)[-1], round(sapply(names(cuts)[-1], function(u) {
      v <- 1 - as.vector(cf %*% cut_weights(volume, cuts[[u]])) / full_vol
      median(vapply(filters$start, function(s) mean(v[gr$hour >= s & gr$hour < s + 24], na.rm = TRUE), 0))
    }), 2), collapse = "; "), "\n")
cat("Correlation on filter days: pred vs share", round(cor(filt2$pred, filt2$share_gt1), 2),
    "| pred_0.81 vs share", round(cor(filt2$pred_0.81, filt2$share_gt1), 2),
    "| pred_0.81 vs pred", round(cor(filt2$pred_0.81, filt2$pred), 2), "\n")
cat("\n0. Sizing efficiency against Table 1\n"); print(round(tab1, 3), row.names = FALSE)
cat("\n0b. Mass scattering efficiency (m2/g) against Fig. 5, read off the page\n"); print(round(fig5, 2), row.names = FALSE)
cat("\n0c. Response per unit volume, relative to 0.4 um\n"); rd <- c(.25, .3, .4, .5, .6, .7, .81, 1, 1.5, 2, 2.5)
print(round(cbind(D = rd, sapply(curves, function(f) f(rd) / f(.4))), 2))
cat("\n4. Definitions of the predicted response\n"); show(defs)
cat("\n1. Truncation\n"); show(trunc_tab)
cat("\n1b. Fall 2022 hours, ratio to GRIMM, with detection limit\n"); show(fall_tab)
cat("\n2. Predicted response and share above 1 um\n"); show(nested)
cat("\n2b. Head to head, ratio (R2_b is predicted response)\n"); show(head_to_head)
cat("\n3. PurpleAir PM2.5 as outcome\n"); show(direct)

# ---- Figure -----------------------------------------------------------------------------

p1 <- trunc_tab[data == "Filters, daily" & bias == "ratio" & measure != kinds[["smd_"]]]
p1[, upper := factor(format(upper_um, drop0trailing = TRUE, trim = TRUE), levels = c("0.6", "0.81", "1", "2.5"))]
p1[, what := factor(measure, levels = kinds[c("pred_", "predlim_", "predall_")],
                    labels = c("Response per volume seen", "Same, with detection limit",
                               "Signal seen per volume to 2.5 \u00b5m"))]
fig_a <- ggplot(p1, aes(upper, R2, colour = what, shape = what, group = what)) +
  geom_line(position = position_dodge(0.35), linewidth = 0.4) +
  geom_pointrange(aes(ymin = R2_lo, ymax = R2_hi), position = position_dodge(0.35), size = 0.35) +
  scale_colour_manual(values = c(blue, orange, dark)) + ylim(0, 1) +
  labs(title = "Upper size limit, filter reference (122 days)", x = "Largest size included (\u00b5m)",
       y = expression(R^2 * " for PurpleAir / filter ratio")) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
fig_b <- ggplot(filt2, aes(share_gt1 * 100, pred_0.81)) +
  geom_point(aes(colour = pmin(ratio, 3)), size = 1.4) +
  scale_colour_viridis_c(name = "PurpleAir / filter", limits = c(0, 3), breaks = 0:3,
                         labels = c("0", "1", "2", "3+")) +
  labs(title = "What a 0.81 \u00b5m cut still captures", x = expression("Share of GRIMM " * PM[2.5] * " above 1 \u00b5m (%)"),
       y = "Predicted response, sizes to 0.81 \u00b5m") +
  theme(legend.title = element_text(size = 8))
ggsave("R_analysis/jpl_size_range_tests.png", fig_a + fig_b + plot_annotation(tag_levels = "a"),
       width = 7.2, height = 4, dpi = 300, bg = "white")
cat("\nWrote 7 CSV files and jpl_size_range_tests.png to R_analysis\n")
