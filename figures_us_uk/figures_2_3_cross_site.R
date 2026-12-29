# Figures 2 and 3 of the paper: measurement bias, calibration and transfer across ASCENT, Manchester and London.
# UK values are read from the result tables of the London and Manchester analyses.
# ASCENT values are read from nested_refitted_intervals.csv (Figure 2), transfer_scores.csv and transfer_refitted_intervals.csv (Figure 3), JPL intervals from jpl_organic_scores.csv.
suppressMessages({library(ggplot2); library(grid); library(patchwork)})
args <- commandArgs(trailingOnly = TRUE)
uk_dir <- if (length(args) >= 1) args[1] else "../london"
out_dir <- if (length(args) >= 2) args[2] else "."
us_dir <- if (length(args) >= 3) args[3] else "../aim1_composition/output"
refit_file <- file.path(us_dir, "nested_refitted_intervals.csv")
cm <- read.csv(file.path(uk_dir, "london_composition_models.csv"), check.names = FALSE)
tr <- read.csv(file.path(uk_dir, "london_transfer.csv"), check.names = FALSE)
au <- read.csv(file.path(uk_dir, "ascent_to_uk.csv"), check.names = FALSE)

# ---------------- Figure 2
# London and Manchester: estimates and refitted 95% intervals of london_composition_models.csv (2,000 resamples of weeks).
uk <- cm[cm$case %in% c("London, main", "Manchester, same terms") & cm$model != "M1", ]
uk$site <- ifelse(uk$case == "London, main", "London (417 days)", "Manchester (441 days)")
# ASCENT (mean of the three primary stations, corrected humidity): nested_refitted_intervals.csv, 2,000 resamples of weeks.
rf <- read.csv(refit_file, check.names = FALSE)
rf <- rf[rf$model != "M1" & rf$site == "Mean", ]
stopifnot(nrow(rf) == 6)
k <- ifelse(rf$measure == "R2", 100, 1)
f4 <- rbind(
  data.frame(site = uk$site, model = uk$model, panel = "A", est = 100 * uk$dR2, lo = 100 * uk$dR2_lo, hi = 100 * uk$dR2_hi),
  data.frame(site = uk$site, model = uk$model, panel = "B", est = uk$dMAE, lo = uk$dMAE_lo, hi = uk$dMAE_hi),
  data.frame(site = "ASCENT (533 station-days)", model = rf$model, panel = ifelse(rf$measure == "R2", "A", "B"),
             est = k * rf$change_from_M1, lo = k * rf$change_lo, hi = k * rf$change_hi))
f4$site <- factor(f4$site, levels = rev(c("ASCENT (533 station-days)", "Manchester (441 days)", "London (417 days)")))
f4$model <- factor(f4$model, levels = c("M4", "M3", "M2"),
                   labels = c("Size and composition (M4)", "Composition (M3)", "Size (M2)"))
write.csv(f4, file.path(out_dir, "figure_2_values.csv"), row.names = FALSE)
th <- theme_classic(base_size = 9) + theme(axis.text = element_text(colour = "black", size = 8),
  legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(size = 9),
  panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))
cols <- c("Size (M2)" = "#1F5A99", "Composition (M3)" = "#C1440E", "Size and composition (M4)" = "black")
shp <- c("Size (M2)" = 17, "Composition (M3)" = 15, "Size and composition (M4)" = 16)
f4$panel <- factor(f4$panel, levels = c("A", "B"),
  labels = c("(A) Increase in bias R\u00b2 (points)", "(B) Change in calibration MAE (\u00b5g/m\u00b3)"))
p4 <- ggplot(f4, aes(est, site, colour = model, shape = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.4, position = position_dodge(width = 0.6)) +
  geom_point(size = 2, position = position_dodge(width = 0.6)) +
  facet_wrap(~panel, scales = "free_x") +
  scale_colour_manual(values = cols, breaks = names(cols)) + scale_shape_manual(values = shp, breaks = names(cols)) +
  labs(x = NULL, y = NULL) + th +
  theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, size = 8.5), panel.spacing = unit(14, "pt"))
ggsave(file.path(out_dir, "figure2.png"), p4, width = 7.2, height = 3.2, dpi = 400)

# ---------------- Figure 3
ts <- read.csv(file.path(us_dir, "transfer_scores.csv"), check.names = FALSE)
ts <- ts[ts$set %in% c("Main", "JPL outside test"), ]
ks <- c("EPA correction" = "EPA correction", "+ humidity, temp." = "Transferred, baseline (M1)", "+ core composition" = "Transferred, with composition (M3)")
st <- c(Lawrenceville = "Lawrenceville", LookRock = "Look Rock", QueensCollege = "Queens College", Rubidoux = "Rubidoux", SouthDeKalb = "South DeKalb", JPL = "JPL")
us <- expand.grid(site = names(st), model = names(ks), stringsAsFactors = FALSE)
us <- data.frame(target = unname(st[us$site]), kind = unname(ks[us$model]),
  MAE = ts$MAE[match(paste(us$site, us$model), paste(ts$site, ts$model))],
  panel = "(A) United States: developed at the other ASCENT stations")
stopifnot(nrow(us) == 18, !anyNA(us$MAE))
g <- function(d, case, lab) {
  x <- d[d$case == case, ]
  o <- data.frame(target = lab, kind = c("Transferred, baseline (M1)", "Transferred, with composition (M3)", "Local baseline (M1)"),
                  MAE = c(x$MAE[x$model == "M1"], x$MAE[x$model == "M3"], x$MAE_local_M1[1]))
  if ("MAE_EPA" %in% names(x)) o <- rbind(o, data.frame(target = lab, kind = "EPA correction", MAE = x$MAE_EPA[1]))
  o
}
ukp <- rbind(
  g(tr, "Manchester to London", "Manchester to London"),
  g(tr, "London to Manchester", "London to Manchester"),
  g(au, "ASCENT to London", "ASCENT to London"),
  g(au, "ASCENT to Manchester", "ASCENT to Manchester"),
  g(au, "ASCENT without Rubidoux to London", "ASCENT without Rubidoux to London"),
  g(au, "ASCENT without Rubidoux to Manchester", "ASCENT without Rubidoux to Manchester"),
  g(au, "ASCENT without LookRock to London", "ASCENT without Look Rock to London"),
  g(au, "ASCENT without LookRock to Manchester", "ASCENT without Look Rock to Manchester"))
ukp$panel <- "(B) United Kingdom: developed at another site or at the primary ASCENT stations"
f5 <- rbind(us, ukp)
f5 <- f5[!(f5$kind == "EPA correction" & grepl("^ASCENT without|^Manchester to|^London to", f5$target)), ]
f5$target <- factor(f5$target, levels = rev(unique(c(us$target[1:6], ukp$target))))
kl <- c("Local baseline (M1)", "Transferred, baseline (M1)", "Transferred, with composition (M3)", "EPA correction")
f5$kind <- factor(f5$kind, levels = kl)
f5$panel <- ifelse(grepl("^\\(A", f5$panel), "A", "B")
# Change in MAE from adding composition (M3 minus M1), with 95% intervals that are already in the result files.
# ASCENT and UK: models refitted in every resample of weeks. JPL: fitted model held fixed, the only interval in the results.
ri <- read.csv(file.path(us_dir, "transfer_refitted_intervals.csv"), check.names = FALSE); ri <- ri[ri$set == "five stations" & ri$site %in% names(st), ]
jp <- read.csv(file.path(us_dir, "jpl_organic_scores.csv"), check.names = FALSE); jp <- jp[jp$calibration == "Transferred" & jp$version == "Reported OM", ]
ub <- rbind(tr[, c("case", "model", "dMAE", "lo", "hi")], au[, c("case", "model", "dMAE", "lo", "hi")]); ub <- ub[ub$model == "M3", ]; ub$case <- sub("LookRock", "Look Rock", ub$case); ub <- ub[ub$case %in% ukp$target, ]
fx <- "95% CI, model held fixed"; rx <- "95% CI, models refitted"
ch <- rbind(data.frame(target = unname(st[ri$site]), change = ri$change, lo = ri$change_lo, hi = ri$change_hi, interval = rx, panel = "A"),
  data.frame(target = "JPL", change = -jp$cut, lo = -jp$hi, hi = -jp$lo, interval = fx, panel = "A"),
  data.frame(target = ub$case, change = ub$dMAE, lo = ub$lo, hi = ub$hi, interval = rx, panel = "B"))
ch$target <- factor(ch$target, levels = levels(f5$target)); ch$interval <- factor(ch$interval, levels = c(rx, fx))
m <- function(k) f5$MAE[match(paste(ch$target, k), paste(f5$target, f5$kind))]
stopifnot(nrow(ch) == 14, !anyDuplicated(ch$target), max(abs(ch$change - (m(kl[3]) - m(kl[2])))) < 1e-9)   # the changes are those of the plotted MAE
write.csv(f5, file.path(out_dir, "figure_3_values.csv"), row.names = FALSE)
write.csv(ch[order(ch$panel, -as.integer(ch$target)), ], file.path(out_dir, "figure_3_changes.csv"), row.names = FALSE)
hd <- c(A = "(A) United States: developed at the other ASCENT stations", B = "(B) United Kingdom: developed at another site or at the primary ASCENT stations")
gr <- theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3), plot.title.position = "plot")
kb <- c("M1, fitted locally", "M1, transferred", "M3, transferred", "EPA correction")   # short names for the legend
left <- function(k) ggplot(f5[f5$panel == k, ], aes(MAE, target, colour = kind, shape = kind)) + geom_point(size = 2, stroke = 0.8) +
  scale_colour_manual(values = setNames(c("grey35", "black", "#C1440E", "#1F5A99"), kl), limits = kl, labels = kb) + scale_shape_manual(values = setNames(c(124, 16, 15, 2), kl), limits = kl, labels = kb) +
  scale_x_continuous(limits = c(0.8, 4.9), breaks = 1:4) + labs(x = if (k == "B") "MAE (\u00b5g/m\u00b3)" else NULL, y = NULL, title = hd[[k]]) + th + gr +
  guides(colour = if (k == "B") guide_legend(nrow = 2) else "none", shape = if (k == "B") guide_legend(nrow = 2) else "none")
right <- function(k) ggplot(ch[ch$panel == k, ], aes(change, target, linetype = interval, shape = interval)) + geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6, colour = "#C1440E", show.legend = TRUE) + geom_point(size = 1.5, colour = "#C1440E", fill = "white", show.legend = TRUE) +
  scale_linetype_manual(values = setNames(c("solid", "21"), c(rx, fx)), limits = c(rx, fx)) + scale_shape_manual(values = setNames(c(15, 22), c(rx, fx)), limits = c(rx, fx)) +
  scale_x_continuous(limits = c(-0.25, 2.05), breaks = c(0, 0.5, 1, 1.5, 2)) + labs(x = if (k == "B") "Change in MAE with composition,\nM3 \u2212 M1 (\u00b5g/m\u00b3)" else NULL, y = NULL) + th + gr +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) + guides(linetype = if (k == "B") guide_legend(nrow = 2) else "none", shape = if (k == "B") guide_legend(nrow = 2) else "none")
p5 <- (left("A") + right("A") + left("B") + right("B")) + plot_layout(ncol = 2, widths = c(1.15, 1), heights = c(6, 8))
ggsave(file.path(out_dir, "figure3.png"), p5, width = 7.2, height = 5.4, dpi = 400)
