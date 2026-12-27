# PurpleAir PM2.5 bias and particle size at NASA JPL (instrument files from NASA JPL)
#
# Run from the Terminal, in the Plantower_size folder:
#   Rscript R_analysis/jpl_bias_analysis.R
# Optional arguments: the data folder, then the output folder.
#
# Needs: data.table, ggplot2, patchwork
#
# Notes on the data
#   - All times are PST (UTC-8), with no daylight saving.
#   - The two SEMS files have their years swapped in their names: the one named 2023 holds
#     Sep-Nov 2022, and the one named 2022 holds May-Jun 2023.
#   - GRIMM is an optical instrument and supplies both the sizes and the hourly reference.
#     The SPARTAN filters are the independent reference.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args     <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else "inputs/jpl_instruments"
out_dir  <- if (length(args) >= 2) args[2] else "R_analysis"
stopifnot(dir.exists(data_dir))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source("R_analysis/jpl_shared.R")

# ---- How much of the bias each size measure explains ------------------------------------

labels <- c(smd = "Sauter diameter, 0.25-1 um", smd_full = "Sauter diameter, 0.1-1 um (stitched)",
            mmd = "Mass median diameter, 0.25-2.5 um", share_gt1 = "Share of PM2.5 above 1 um",
            pred = "Predicted response", pred_limit = "Predicted response, with detection limit")
explain <- function(data, set, xs) {
  rbindlist(lapply(xs, function(x) rbindlist(lapply(c("ratio", "diff"), function(y) {
    cbind(data.table(data = set, measure = labels[[x]], bias = y), r2_ci(data, y, x),
          R2_rh_pm = r2(data, y, c("pa_rh", "ref")),
          R2_rh_pm_plus = r2(data, y, c("pa_rh", "ref", x)))
  }))))
}
res <- rbind(
  explain(hourly,  "Hourly, GRIMM reference", size_vars),
  explain(daily,   "Daily, GRIMM reference",  size_vars),
  explain(filters, "Daily, SPARTAN filter reference", size_vars),
  explain(fall,    "Hourly, fall 2022, GRIMM reference", c("smd", "smd_full")),
  explain(spring,  "Hourly, May 2023, GRIMM reference",  c("smd", "smd_full")))

fwrite(res, file.path(out_dir, "jpl_bias_r2.csv"))
fwrite(sens, file.path(out_dir, "jpl_stitching_sensitivity.csv"))
fwrite(overlap_tab, file.path(out_dir, "jpl_sems_grimm_overlap.csv"))

cat("\nHours:", nrow(hourly), " days:", nrow(daily), " filters:", nrow(filters), "of", n_filters,
    " fall 2022 stitched hours:", nrow(fall), " May 2023:", nrow(spring), "\n\n")
options(width = 200)
print(res[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
cat("\nSEMS / GRIMM counts in the overlap\n"); print(overlap_tab[, sems_over_grimm := round(sems_over_grimm, 2)])
cat("\nStitching choices, fall 2022\n"); print(sens[, lapply(.SD, round, 3)])

# ---- Figure -----------------------------------------------------------------------------

theme_set(theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7.5, colour = "black"), plot.title = element_text(size = 9),
        plot.tag = element_text(face = "bold", size = 11), legend.title = element_blank(),
        legend.position = "bottom"))
blue <- "#1F6FA8"; orange <- "#C4622D"; dark <- "#4B4B4B"
one <- geom_hline(yintercept = 1, linetype = "dashed", colour = "#6B6B6B", linewidth = 0.4)

bin_medians <- function(data, x, k) {
  d <- data.table(x = data[[x]], y = data$ratio)
  d[, b := cut(x, unique(quantile(x, seq(0, 1, length.out = k + 1))), include.lowest = TRUE)]
  d[, .(x = median(x), y = median(y), lo = quantile(y, .25), hi = quantile(y, .75)), by = b]
}
ratio_panel <- function(data, x, k, colour, title, xlab, xlim) {
  shown <- data[data[[x]] >= xlim[1] & data[[x]] <= xlim[2] & ratio <= 3.2]
  ggplot(shown, aes(.data[[x]], ratio)) +
    geom_point(size = 0.25, colour = "#C9CDD2", alpha = 0.4) + one +
    geom_pointrange(data = bin_medians(data, x, k), aes(x, y, ymin = lo, ymax = hi),
                    colour = colour, size = 0.35, linewidth = 0.6) +
    coord_cartesian(xlim = xlim, ylim = c(-0.05, 3.25)) +
    labs(title = title, x = xlab, y = expression("PurpleAir / GRIMM " * PM[2.5]))
}
p_a <- ratio_panel(hourly, "smd", 10, blue, "GRIMM only, all hours",
                   "Sauter mean diameter, 0.25\u20131 \u00b5m (nm)", c(300, 520))
p_b <- ratio_panel(fall, "smd_full", 8, orange, "SEMS + GRIMM, fall 2022",
                   "Sauter mean diameter, 0.1\u20131 \u00b5m (nm)", c(165, 385))
p_c <- ggplot(filters, aes(pred, ratio)) +
  geom_point(shape = 1, size = 1.5, colour = dark) + one +
  labs(title = "Independent filter reference, daily", x = "Predicted response per unit volume",
       y = expression("PurpleAir / filter " * PM[2.5]))
short <- c("Sauter diameter,\n0.25\u20131 \u00b5m", "Mass median diameter,\n0.25\u20132.5 \u00b5m",
           "Share of PM2.5\nabove 1 \u00b5m", "Predicted\nresponse", "Predicted response,\ndetection limit")
d_plot <- res[data == "Daily, SPARTAN filter reference"]
d_plot[, name := factor(short[match(measure, labels[size_vars])], levels = rev(short))]
d_plot[, outcome := factor(fifelse(bias == "ratio", "Ratio", "Difference"), levels = c("Ratio", "Difference"))]
p_d <- ggplot(d_plot, aes(R2, name, colour = outcome, shape = outcome)) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = -0.5),
                  size = 0.35, linewidth = 0.6) +
  scale_colour_manual(values = c(Ratio = blue, Difference = orange)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
  labs(title = "Bias against filters explained", x = expression(R^2 * " (95% interval)"), y = NULL) +
  theme(panel.grid.major.x = element_line(colour = "#E5E5E5", linewidth = 0.3))

fig <- (p_a + p_b) / (p_c + p_d) + plot_annotation(tag_levels = "a")
ggsave(file.path(out_dir, "jpl_bias_vs_size_R.png"), fig, width = 7.2, height = 6.2, dpi = 300, bg = "white")
cat("\nWrote results to", normalizePath(out_dir), "\n")
