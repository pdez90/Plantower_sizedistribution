# JPL two-level test: does bias depend on how much mass is above 1 um (level 1), on how the
# particles below 1 um are distributed (level 2), or both? Level 2 measures use 0.25 to 1 um only.
# Run in the Plantower_size folder:  Rscript R_analysis/jpl_two_level_test.R
# It first runs jpl_size_range_tests.R, which defines the data, curves and test functions.

invisible(capture.output(suppressMessages(source("R_analysis/jpl_size_range_tests.R"))))
set.seed(4)

# ---- Level 2 measures, computed only from sizes below 1 um ------------------------------

v1 <- sweep(cf, 2, cut_weights(volume, 1), `*`)          # volume in each bin, up to 1 um
tot1 <- rowSums(v1)
cum1 <- t(apply(v1, 1, cumsum)) / tot1
i1 <- max.col(cum1 >= 0.5, ties.method = "first"); r1 <- seq_len(nrow(cum1))
b1 <- ifelse(i1 > 1, cum1[cbind(r1, pmax(i1 - 1, 1))], 0)
f1 <- (0.5 - b1) / (cum1[cbind(r1, i1)] - b1)
lo <- bin_lo[fine]; hi <- bin_hi[fine]
gr[, `:=`(resp1 = as.vector(cf %*% cut_weights(function(d) volume(d) * curves$v2_fig5(d), 1)) / tot1,
          mmd1 = 1000 * lo[i1] * (hi[i1] / lo[i1])^f1,
          part_a = as.vector(cf %*% cut_weights(volume, 0.4)) / tot1,         # 0.25 to 0.4 um
          part_b = as.vector(cf %*% cut_weights(volume, 0.65, 0.4)) / tot1)]  # 0.4 to 0.65 um
new <- c("resp1", "mmd1", "part_a", "part_b")

# ---- Same hours, days and filters as before ---------------------------------------------

add <- gr[!is.na(g_pm25), c("hour", new), with = FALSE]
by_day <- merge(both[, .(hour)], add, by = "hour")[, lapply(.SD, mean), by = .(day = day_id(hour)), .SDcols = new]
by_filter <- rbindlist(lapply(filters$start, function(s)
  add[hour >= s & hour < s + 24, lapply(.SD, mean), .SDcols = new]))
sets <- list(`Filters, daily` = cbind(filt2, by_filter), `GRIMM, daily` = merge(daily2, by_day, by = "day"))
stopifnot(nrow(sets[[2]]) == nrow(daily2), !anyNA(sets[[1]]$resp1), !anyNA(sets[[2]]$mmd1))

level2 <- list(`Predicted response, main` = "resp1", `Predicted response, Eq. 16` = "pred_1",
               `Mass median diameter` = "mmd1", `Sauter diameter` = "smd",
               `Volume in three size groups` = c("part_a", "part_b"),
               `All of these together` = c("resp1", "mmd1", "smd", "part_a", "part_b"))

# ---- 1. Both orders, three outcomes -----------------------------------------------------
# For PurpleAir PM2.5 the size terms multiply the reference: PA = a + b ref + c RH + d (ref x size)

two_level <- function(d, y, base, share, x) {
  one <- function(a, b) { z <- compare(d, y, a, b); setNames(as.list(z), names(z)) }
  up   <- one(c(base, share), c(base, share, x))         # what sizes below 1 um add to the share
  down <- one(c(base, x), c(base, x, share))             # what the share adds to sizes below 1 um
  gap  <- one(c(base, x), c(base, share))                # share alone minus sizes below 1 um alone
  data.table(R2_share = up$R2_a, R2_below1 = down$R2_a, R2_both = up$R2_b,
             below1_adds = up$change, below1_lo = up$lo, below1_hi = up$hi,
             share_adds = down$change, share_lo = down$lo, share_hi = down$hi,
             share_minus_below1 = gap$change, gap_lo = gap$lo, gap_hi = gap$hi,
             out_share = month_out(d, y, c(base, share)), out_below1 = month_out(d, y, c(base, x)),
             out_both = month_out(d, y, c(base, share, x)))
}
with_products <- function(d, xs) {
  d <- copy(d); for (x in xs) d[, paste0("ref_x_", x) := ref * (get(x) - mean(get(x)))]; d
}
run <- function(d, label, share = "share_gt1") {
  dp <- with_products(d, c(share, unique(unlist(level2)))); px <- function(x) paste0("ref_x_", x)
  rbindlist(lapply(names(level2), function(nm) { x <- level2[[nm]]; rbind(
    cbind(data.table(outcome = "ratio"), two_level(d, "ratio", NULL, share, x)),
    cbind(data.table(outcome = "ratio, given RH and PM2.5"), two_level(d, "ratio", base_vars, share, x)),
    cbind(data.table(outcome = "difference"), two_level(d, "diff", NULL, share, x)),
    cbind(data.table(outcome = "PurpleAir PM2.5"), two_level(dp, "pa", c("ref", "pa_rh"), px(share), px(x)))
  )[, below1_measure := nm] }))[, data := label][]
}
main <- rbindlist(lapply(names(sets), function(s) run(sets[[s]], s)))
setcolorder(main, c("data", "outcome", "below1_measure"))

# The share from GRIMM particle volume instead of GRIMM's own PM1 and PM2.5
alt <- rbindlist(lapply(names(sets), function(s) run(sets[[s]], s, "share_vol_gt1")))
setcolorder(alt, c("data", "outcome", "below1_measure"))
overlap <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(c("resp1", "pred_1", "mmd1", "smd"), function(x)
  data.table(data = s, below1_measure = x, r_with_share = cor(sets[[s]][[x]], sets[[s]]$share_gt1))))))

# ---- 2. Which days have the largest errors? ---------------------------------------------

quarters <- rbindlist(lapply(names(sets), function(s) {
  d <- copy(sets[[s]]); d[, q := cut(rank(share_gt1, ties.method = "first"), 4, labels = FALSE)]
  d[, .(data = s, n = .N, share_above_1um = mean(share_gt1), reference = mean(ref), purpleair = mean(pa),
        total_ratio = mean(pa) / mean(ref), median_ratio = median(ratio), mean_diff = mean(diff),
        mean_abs_diff = mean(abs(diff))), keyby = .(quarter = q)]
}))
grid <- rbindlist(lapply(names(sets), function(s) {
  d <- copy(sets[[s]])
  third <- function(v) cut(rank(v, ties.method = "first"), 3, labels = c("low", "middle", "high"))
  d[, `:=`(share = third(share_gt1), response_below1 = third(resp1))]
  d[, .(data = s, n = .N, median_ratio = median(ratio)), keyby = .(share, response_below1)]
}))

# ---- 3. Reaching below 0.25 um: fall 2022 hours, SEMS 0.1 to 0.25 um + GRIMM to 1 um ----

h <- hourly2[hour %in% fall$hour]
j <- match(h$hour, gr$hour); js <- match(h$hour, sems_fall$hour)
k <- sems_fall$d >= 0.1 & sems_fall$d < 0.25; dk <- sems_fall$d[k]; ns <- sems_fall$n[js, k]
h[, resp1 := gr$resp1[j]]
h[, resp1_from_0.1 := as.vector(ns %*% vapply(dk, function(d) volume(d) * curves$v2_fig5(d), 0) +
                                  cf[j, ] %*% cut_weights(function(d) volume(d) * curves$v2_fig5(d), 1)) /
    as.vector(ns %*% volume(dk) + cf[j, ] %*% cut_weights(volume, 1))]
h <- h[is.finite(resp1_from_0.1) & is.finite(share_gt1)]
fall_two <- rbindlist(lapply(c("resp1", "resp1_from_0.1"), function(x) cbind(
  data.table(below1_measure = x, hours = nrow(h), weeks = uniqueN(h$week)), two_level(h, "ratio", NULL, "share_gt1", x))))

# ---- Save and print ---------------------------------------------------------------------

out <- list(two_level = main, two_level_volume_share = alt, two_level_overlap = overlap,
            two_level_quarters = quarters, two_level_grid = grid, two_level_fall2022 = fall_two)
for (nm in names(out)) {
  fwrite(out[[nm]], sprintf("R_analysis/jpl_%s.csv", nm))
  cat("\n", nm, "\n", sep = ""); show(out[[nm]])
}

# ---- Figure -----------------------------------------------------------------------------

pd <- main[outcome %in% c("ratio", "difference", "PurpleAir PM2.5") & below1_measure != "Predicted response, Eq. 16"]
pd <- rbind(pd[, .(data, outcome, below1_measure, what = "Share above 1 \u00b5m, added last", v = share_adds, lo = share_lo, hi = share_hi)],
            pd[, .(data, outcome, below1_measure, what = "Sizes below 1 \u00b5m, added last", v = below1_adds, lo = below1_lo, hi = below1_hi)])
pd[, `:=`(below1_measure = factor(below1_measure, levels = rev(names(level2))),
          outcome = factor(outcome, levels = c("ratio", "difference", "PurpleAir PM2.5"),
                           labels = c("PurpleAir / reference", "PurpleAir - reference", "PurpleAir PM2.5")),
          data = factor(data, levels = names(sets), labels = c("Filters", "GRIMM")))]
fig <- ggplot(pd, aes(v, below1_measure, colour = what, shape = what)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(0.5), size = 0.3) +
  facet_grid(data ~ outcome) + scale_colour_manual(values = c(orange, blue)) +
  labs(x = expression("Gain in " * R^2 * " when added last (95% interval)"), y = "Measure of sizes below 1 \u00b5m",
       colour = NULL, shape = NULL) + theme(legend.position = "bottom", panel.spacing.x = unit(10, "pt"))
ggsave("R_analysis/jpl_two_level_test.png", fig, width = 7.2, height = 4.4, dpi = 300, bg = "white")
cat("\nWrote 6 CSV files and jpl_two_level_test.png to R_analysis\n")
