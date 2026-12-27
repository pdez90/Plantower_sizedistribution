# JPL results with the same main predicted response as ASCENT: Table 1 sizing efficiency with the
# drop below 0.30 um drawn in Fig. 5 (v2_fig5). Equation 16 with no drop is kept beside it.
# Run in the Plantower_size folder:  Rscript R_analysis/jpl_main_response.R
# It first runs jpl_size_range_tests.R, which defines the data, curves and test functions.

invisible(capture.output(suppressMessages(source("R_analysis/jpl_size_range_tests.R"))))
set.seed(3)

mv <- paste0("main_", names(cuts))
for (u in names(cuts)) {
  hi <- if (u == "full") Inf else cuts[[u]]
  gr[, paste0("main_", u) := as.vector(cf %*% cut_weights(function(d) volume(d) * curves$v2_fig5(d), hi)) /
       as.vector(cf %*% cut_weights(volume, hi))]
}
add <- gr[!is.na(g_pm25), c("hour", mv), with = FALSE]
by_day <- merge(both[, .(hour)], add, by = "hour")[, lapply(.SD, mean), by = .(day = day_id(hour)), .SDcols = mv]
by_filter <- rbindlist(lapply(filters$start, function(s)
  add[hour >= s & hour < s + 24, lapply(.SD, mean), .SDcols = mv]))
sets <- list(`Filters, daily` = cbind(filt2, by_filter), `GRIMM, daily` = merge(daily2, by_day, by = "day"))
stopifnot(nrow(sets[[2]]) == nrow(daily2), isTRUE(all.equal(sets[[1]]$main_full, sets[[1]]$v2_fig5_full)),
          isTRUE(all.equal(sets[[2]]$main_0.81, sets[[2]]$v2_fig5_0.81)))

each <- function(f) rbindlist(lapply(names(sets), function(s)
  rbindlist(lapply(c("ratio", "diff"), function(y) cbind(data.table(data = s, bias = y), f(sets[[s]], y))))))

# 1. Upper size limit, same days, paired intervals for the change from the full range
m_trunc <- each(function(d, y) rbindlist(lapply(c("main_", "pred_"), function(k) rbindlist(lapply(names(cuts), function(u) {
  x <- paste0(k, u); ci <- r2_ci(d, y, x, B = N)
  ch <- if (u == "full") data.table(change = 0, lo = NA_real_, hi = NA_real_) else
    compare(d, y, paste0(k, "full"), x)[, .(change, lo, hi)]
  data.table(version = if (k == "main_") "Main (Fig. 5)" else "Eq. 16, no drop",
             upper_um = if (u == "full") 2.5 else cuts[[u]], n = ci$n, R2 = ci$R2, R2_lo = ci$lo, R2_hi = ci$hi,
             sign = ci$slope_sign, change = ch$change, change_lo = ch$lo, change_hi = ch$hi,
             month_out_R2 = month_out(d, y, x))
})))))

# 2. Response against the share of mass above 1 um
m_pairs <- list(c("share_gt1", "main_full", "adds response to share"), c("main_full", "share_gt1", "adds share to response"),
                c("share_gt1", "main_0.81", "adds response to 0.81 um to share"))
m_nested <- each(function(d, y) rbindlist(lapply(m_pairs, function(p) rbindlist(lapply(c(FALSE, TRUE), function(adj) {
  a <- c(if (adj) base_vars, p[1]); b <- c(a, p[2])
  cbind(data.table(test = p[3], with_rh_pm = adj), compare(d, y, a, b),
        month_out_a = month_out(d, y, a), month_out_b = month_out(d, y, b))
})))))

# 3. Main response against each rival (R2_b is the main response)
m_head <- each(function(d, y) rbindlist(lapply(c("smd", "mmd", "share_gt1", "pred_full", "main_0.81"), function(r)
  cbind(data.table(rival = r), compare(d, y, r, "main_full")))))

# 4. PurpleAir PM2.5 as the outcome: a + b ref + c RH + d (ref x response)
m_direct <- rbindlist(lapply(names(sets), function(s) {
  d <- copy(sets[[s]]); base <- c("ref", "pa_rh")
  xs <- c("main_full", "main_0.81", "share_gt1")
  for (x in xs) d[, paste0("rx_", x) := ref * (get(x) - mean(get(x)))]
  rbindlist(lapply(list("rx_main_full", "rx_main_0.81", "rx_share_gt1", c("rx_share_gt1", "rx_main_full")), function(e)
    cbind(data.table(data = s, added = paste(e, collapse = " + ")), compare(d, "pa", base, c(base, e)),
          rmse = sqrt(mean(.lm.fit(design(d, c(base, e)), d$pa)$residuals^2)),
          month_out_base = month_out(d, "pa", base), month_out = month_out(d, "pa", c(base, e)))))
}))

out <- list(truncation = m_trunc, response_vs_share = m_nested, head_to_head = m_head, purpleair_outcome = m_direct)
for (nm in names(out)) {
  fwrite(out[[nm]], sprintf("R_analysis/jpl_main_%s.csv", nm))
  cat("\n", nm, "\n", sep = ""); show(out[[nm]])
}

pd <- m_trunc[bias == "ratio"]
pd[, upper := factor(format(upper_um, drop0trailing = TRUE, trim = TRUE), levels = c("0.6", "0.81", "1", "2.5"))]
pd[, reference := factor(data, levels = names(sets), labels = c("Filter reference", "GRIMM reference"))]
fig <- ggplot(pd, aes(upper, R2, colour = version, shape = version, group = version)) +
  geom_line(position = position_dodge(0.35), linewidth = 0.4) +
  geom_pointrange(aes(ymin = R2_lo, ymax = R2_hi), position = position_dodge(0.35), size = 0.35) +
  facet_wrap(~reference) + scale_colour_manual(values = c(orange, blue)) + ylim(0, 1) +
  labs(x = "Largest size included (\u00b5m)", y = expression(R^2 * " for daily PurpleAir / reference"),
       colour = NULL, shape = NULL) + theme(legend.position = "bottom")
ggsave("R_analysis/jpl_main_truncation.png", fig, width = 7.2, height = 3.8, dpi = 300, bg = "white")
cat("\nWrote 4 CSV files and jpl_main_truncation.png to R_analysis\n")

# 5. Size of the effect, for one table with ASCENT: slope of the ratio on the response, and the
# percent rise in the ratio per 1 percent rise in the response (at the means, and from log-log)
effect <- function(d, x) {
  one <- function(i) {
    X <- d[[x]][i]; Y <- d$ratio[i]; b <- cov(X, Y) / var(X); k <- X > 0 & Y > 0
    c(slope = b, pct_at_means = b * mean(X) / mean(Y), pct_log_log = cov(log(X[k]), log(Y[k])) / var(log(X[k])))
  }
  w <- week_rows(d)
  q <- apply(replicate(N, one(unlist(w[sample(length(w), replace = TRUE)], use.names = FALSE))), 1,
             quantile, c(.025, .975))
  e <- one(seq_len(nrow(d)))
  data.table(measure = x, n = nrow(d), R2 = cor(d[[x]], d$ratio)^2, mean_response = mean(d[[x]]),
             quantity = names(e), estimate = e, lo = q[1, ], hi = q[2, ])
}
m_effect <- rbindlist(lapply(names(sets), function(s) cbind(data.table(data = s),
  rbindlist(lapply(c("main_full", "main_0.81", "pred_full", "pred_0.81"), function(x) effect(sets[[s]], x))))))
fwrite(m_effect, "R_analysis/jpl_main_effect_size.csv")
cat("\neffect_size\n"); show(m_effect)
