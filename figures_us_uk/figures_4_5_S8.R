# Figures 4, 5 and S8 of the paper: performance of the model at every site, response to small particles, transfer between sites.
# Every value is read from result tables of this repository. Run in this folder, after figure_S7_uk_sites.R: Rscript figures_4_5_S8.R
library(data.table); library(ggplot2); library(grid)
# Place plots on one page: each entry gives the plot and its left, bottom, width and height as fractions of the page.
place <- function(...) { grid.newpage(); for (z in list(...)) print(z[[1]], vp = viewport(x = z[[2]], y = z[[3]], width = z[[4]], height = z[[5]], just = c("left", "bottom"))) }
a <- commandArgs(TRUE)
root <- if (length(a) >= 1) a[1] else ".."
out  <- if (length(a) >= 2) a[2] else "."
here <- if (length(a) >= 3) a[3] else "."
th <- theme_classic(base_size = 9) + theme(axis.text = element_text(colour = "black", size = 8),
  legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8),
  plot.title = element_text(size = 9, face = "bold"), plot.title.position = "plot",
  panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))
cols <- c("Total particle volume" = "#6B6B6B", "Default optical model" = "#0072B2", "Without attenuation" = "#D55E00")
shp  <- c("Total particle volume" = 15, "Default optical model" = 16, "Without attenuation" = 17)

# ---- Figure 4: performance of the model across monitoring environments
cl <- fread(file.path(root, "common_model/common_local.csv"))
nm <- c("Total volume" = "Total particle volume", "Figure 5 model" = "Default optical model", "No attenuation" = "Without attenuation")
A <- cl[model %in% names(nm)][, pred := factor(nm[model], names(cols))]
sites <- c("Manchester, to Aug 2020" = "Manchester, first period", "Manchester, Sep 2020 to 23 Aug 2021" = "Manchester, second period",
  "Manchester, from 24 Aug 2021" = "Manchester, third period", "London" = "London", "Rubidoux" = "Rubidoux",
  "Look Rock" = "Look Rock", "South DeKalb" = "South DeKalb", "Denver La Casa" = "Denver La Casa")
A[, lab := factor(paste0(sites[site], " (", days, ")"), rev(unique(paste0(sites[site], " (", days, ")")[order(match(site, names(sites)))])))]
cat("Figure 2A, R2 (%):\n"); print(dcast(A, lab ~ pred, value.var = "R2")[, lapply(.SD, function(x) if (is.numeric(x)) round(100 * x, 1) else x)])
p2a <- ggplot(A, aes(100 * R2, lab, colour = pred, shape = pred)) + geom_point(size = 2) +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) + scale_x_continuous(limits = c(60, 100)) +
  labs(x = expression(R^2 * " in excluded months (%)"), y = NULL, title = "A  Mobility diameters, 0.017-0.60 µm (days)") + th
vc <- fread(file.path(root, "manchester/manchester_volume_cutoffs.csv"))
f3 <- fread(file.path(here, "figure_S7_values.csv"))[1]
B <- data.table(lab = c("Particle volume below 2.5 µm", "Default signal", "Signal without attenuation", "Particle volume below 0.81 µm", "Particle volume below 0.5 µm"),
  R2 = c(vc[cut == 2.5, R2_B], f3$fig5, f3$noatt, vc[cut == 0.81, R2_B], vc[cut == 0.5, R2_B]),
  kind = c("Total particle volume", "Default optical model", "Without attenuation", "Total particle volume", "Total particle volume"))
B[, lab := factor(lab, rev(lab))]
cat("Figure 2B, R2 (%):\n"); print(B[, .(lab, R2 = round(100 * R2, 1))])
p2b <- ggplot(B, aes(100 * R2, lab, fill = kind)) + geom_col(width = 0.6) + geom_text(aes(label = sprintf("%.1f", 100 * R2)), hjust = -0.2, size = 2.8) +
  scale_fill_manual(values = cols, guide = "none") + scale_x_continuous(limits = c(0, 122), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = expression(R^2 * " in excluded months (%)"), y = NULL, title = "B  Manchester, optical diameters to 2.5 µm (815 days)") + th
png(file.path(out, "figure4.png"), width = 7.2, height = 3.4, units = "in", res = 400)
place(list(p2a, 0, 0, 0.53, 1), list(p2b, 0.53, 0.12, 0.47, 0.88)); dev.off()

# ---- Figure S8: transfer of the physical-optical model between sites
tr <- fread(file.path(root, "common_model/common_transfer.csv"))
bad <- c("Manchester, Sep 2020 to 23 Aug 2021", "Manchester, from 24 Aug 2021")
tr <- tr[weather == FALSE & train != "All other sites" & !(train %in% bad) & !(test %in% bad) & model %in% names(nm)]
tr[, pred := factor(nm[model], names(cols))]
T <- melt(tr[, .(train, test, pred, `Transferred unchanged` = RMSE, `After removal of the mean error at the destination` = RMSE_shape, `Fitted locally` = RMSE_local)],
          id.vars = c("train", "test", "pred"), variable.name = "how", value.name = "rmse")
cat("Figure S8, pairs and mean RMSE:\n"); print(dcast(T[, .(n = .N, mean = round(mean(rmse), 2)), by = .(pred, how)], pred + n ~ how, value.var = "mean"))
M <- T[, .(rmse = mean(rmse)), by = .(pred, how)]; set.seed(1) # the points are spread at random
p3 <- ggplot(T, aes(pred, rmse, colour = pred)) + geom_jitter(width = 0.15, height = 0, size = 0.8, alpha = 0.45, shape = 16) +
  geom_point(data = M, shape = 95, size = 9, colour = "black") + geom_text(data = M, aes(label = sprintf("%.2f", rmse)), colour = "black", size = 2.8, nudge_x = 0.42) +
  facet_wrap(~how, labeller = label_wrap_gen(28)) + scale_colour_manual(values = cols, guide = "none") +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", sub("Default optical", "Default", sub("Total particle", "Total", x)))) + scale_y_continuous(limits = c(0, NA)) +
  labs(x = NULL, y = "RMSE of predicted ln(PurpleAir reading)") + th + theme(strip.background = element_blank(), strip.text = element_text(size = 8.5, face = "bold"),
  panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))
ggsave(file.path(out, "figureS8.png"), p3, width = 7.2, height = 3.3, dpi = 400)

# ---- Figure 5: small-particle response, growth and recovery simulations
# Table S71 (Figure 4B). Reduction in RMSE when the attenuation is removed: A minus B without growth, C minus D after growth. Laser 4.8 C warmer than the air. In every interval weeks were resampled and all models fitted again.
g1 <- function(dataset, days, x, y) data.table(dataset, days, without_growth = -x[1], wg_lo = -x[3], wg_hi = -x[2], after_growth = -y[1], ag_lo = -y[3], ag_hi = -y[2])
mg <- fread(file.path(root, "manchester/manchester_attenuation_and_growth.csv"))[predictors == "outdoor" & growth_humidity == "out4.8"]
mn <- c("FIDAS converted to 1.52" = "Manchester, optical diameters", "SMPS alone, to 31 Aug 2020" = "Manchester, first period",
        "SMPS alone, 1 Sep 2020 to 23 Aug 2021" = "Manchester, second period", "SMPS alone, from 24 Aug 2021" = "Manchester, third period")
lg <- fread(file.path(root, "london/london_attenuation_and_water_uptake.csv"))[case == "Main: laser 4.8 C warmer"]
ag <- fread(file.path(root, "detection_humidity/two_by_two_differences.csv"))[outcome == "ln PurpleAir" & no_growth_index == "1.52" & laser_RH == "PurpleAir, +4.8 C" & site == "Mean"]
stopifnot(names(mn) %in% mg$sizes, nrow(lg) == 1, nrow(ag) == 10)
as3 <- function(w, k) { z <- ag[validation == w & comparison == k]; stopifnot(nrow(z) == 1); unlist(z[, .(est, lo, hi)]) }
v <- rbind(rbindlist(lapply(names(mn), function(s) { z <- mg[sizes == s]; stopifnot(nrow(z) == 1)
             g1(mn[[s]], z$days, unlist(z[, .(B_minus_A, B_minus_A_refit_lo, B_minus_A_refit_hi)]), unlist(z[, .(D_minus_C, D_minus_C_refit_lo, D_minus_C_refit_hi)])) })),
           g1("London", lg$days, unlist(lg[, .(BA, BA_refit_lo, BA_refit_hi)]), unlist(lg[, .(DC, DC_refit_lo, DC_refit_hi)])),
           g1("ASCENT, three primary stations", 518, as3("excluded months", "B-A"), as3("excluded months", "D-C")),
           g1("ASCENT, excluded stations", 518, as3("new stations", "B-A"), as3("new stations", "D-C")))
fwrite(v, file.path(out, "figure_5B_values.csv")); cat("Figure 5B, reduction in RMSE:\n"); print(v[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
L <- rbind(v[, .(dataset, days, what = "Without growth", d = without_growth, lo = wg_lo, hi = wg_hi)],
           v[, .(dataset, days, what = "After growth at the humidity of detection", d = after_growth, lo = ag_lo, hi = ag_hi)])
L[, lab := factor(paste0(dataset, " (", days, ")"), rev(unique(paste0(dataset, " (", days, ")"))))]
L[, what := factor(what, c("Without growth", "After growth at the humidity of detection"))]
p4a <- ggplot(L, aes(d, lab, colour = what, shape = what)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.55), size = 0.3, linewidth = 0.4) +
  scale_colour_manual(values = c("#D55E00", "#0072B2")) + scale_shape_manual(values = c(17, 16)) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Reduction in RMSE without attenuation", y = NULL, title = "B  Removing the attenuation (days)") + th
# Response function (Table S5 gives some of these values), with and without the additional small-particle attenuation
rf <- fread(file.path(root, "ascent_purpleair/mechanism/output/M_M6_response_table.csv"))[, .(diameter_um, scattering_per_volume = scattering_per_volume_um1, sizing_efficiency = sizing_table1, attenuation_factor = detection_fig5)]
RF <- rbind(rf[, .(d = diameter_um, r = scattering_per_volume * sizing_efficiency * attenuation_factor, what = "Default optical model")],
            rf[, .(d = diameter_um, r = scattering_per_volume * sizing_efficiency, what = "Without attenuation")])
RF[, what := factor(what, c("Default optical model", "Without attenuation"))]
p4r <- ggplot(RF[d <= 1], aes(d, r, colour = what, linetype = what)) + geom_line(linewidth = 0.6) +
  scale_colour_manual(values = c("#0072B2", "#D55E00")) + scale_linetype_manual(values = c(1, 2)) +
  scale_x_continuous(breaks = c(0.1, 0.3, 0.5, 0.7, 1.0)) + guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Particle diameter (µm)", y = expression("Response per volume (" * µm^-1 * ")"), title = "A  Modeled response") + th
pm <- fread(file.path(root, "small_particle_response/results/pooled_midpoint.csv"))[version == "main" & model == 1]
pm[, g := factor(ifelse(growth, "Growth modeled", "No growth"), c("Growth modeled", "No growth"))]
cat("Figure 4C, lowest relative RMSE:\n"); print(pm[, .SD[which.min(relative_RMSE), .(D50, relative_RMSE = round(relative_RMSE, 3))], by = g])
p4b <- ggplot(pm, aes(D50, relative_RMSE, colour = g, fill = g, linetype = g)) + geom_hline(yintercept = 1, linetype = 2, linewidth = 0.3) +
  geom_vline(xintercept = 0.25, colour = "grey50", linewidth = 0.3) +
  geom_ribbon(aes(ymin = refit_lo, ymax = refit_hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.6) +
  annotate("text", x = 0.252, y = max(pm$refit_hi), label = "Default", hjust = 0, vjust = 1, size = 2.6, colour = "grey30") +
  scale_colour_manual(values = c("#0072B2", "#D55E00")) + scale_fill_manual(values = c("#0072B2", "#D55E00")) +
  labs(x = "Assumed threshold midpoint (µm)", y = "RMSE relative to no attenuation", title = "C  Assumed thresholds, six places") + th
rc <- fread(file.path(root, "small_particle_response/results/recovery_test_all_places.csv"))[true_midpoint == "0.25" & analyst_models_growth == TRUE &
  case %in% c("noise only", "growth too small", "sizes 10% low", "sizes 10% low, growth too small")]
rc <- rc[, .(case, median_estimate, lo, hi, `at_or_below_0.20`)]
r2 <- fread(file.path(root, "small_particle_response/results/recovery_combined_errors.csv"))[case == "Final: instrument-specific size errors" & true_midpoint == "0.25",
  .(case, median_estimate = median, lo, hi, `at_or_below_0.20`)]
stopifnot(nrow(r2) == 1); rc <- rbind(rc, r2)
rn <- c("noise only" = "Random noise only", "Final: instrument-specific size errors" = "Errors justified for\neach instrument", "growth too small" = "Growth underestimated",
        "sizes 10% low" = "Diameters 10% too small", "sizes 10% low, growth too small" = "Both errors")
rc[, lab := factor(rn[case], rev(rn))]
rc[, pct := ifelse(`at_or_below_0.20` > 0 & `at_or_below_0.20` < 0.01, sprintf("%.1f%%", 100 * `at_or_below_0.20`), sprintf("%.0f%%", 100 * `at_or_below_0.20`))]
cat("Figure 4D:\n"); print(rc[, .(lab, median_estimate, lo, hi, share = `at_or_below_0.20`)])
p4c <- ggplot(rc, aes(median_estimate, lab)) + geom_vline(xintercept = 0.25, colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 0.20, linetype = 3, linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.4) +
  geom_text(aes(x = 0.335, label = pct), size = 2.8, hjust = 1) +
  annotate("text", x = 0.335, y = 5.55, label = "at or below 0.20 µm", size = 2.5, hjust = 1) +
  scale_x_continuous(limits = c(min(0.145, rc$lo - 0.005), 0.335), breaks = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30)) + scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  annotate("text", x = 0.252, y = 0.55, label = "true", size = 2.5, hjust = 0, colour = "grey30") +
  labs(x = "Estimated midpoint (µm)", y = NULL, title = "D  Recovery simulations") + th
png(file.path(out, "figure5.png"), width = 7.2, height = 6.2, units = "in", res = 400)
place(list(p4r, 0, 0.49, 0.33, 0.51), list(p4a, 0.33, 0.49, 0.67, 0.51), list(p4b, 0, 0, 0.49, 0.49), list(p4c, 0.49, 0.075, 0.51, 0.415)); dev.off()
graphics.off()
