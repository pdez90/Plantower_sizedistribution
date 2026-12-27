# Panels for the expanded Figure 2. Run in this folder after wu_boor_response.R:  Rscript wu_boor_figure2.R
# Uses wu_boor_city_values.csv, the project's response curves and ../R_analysis/jpl_main_truncation.csv (JPL results, unchanged)
suppressMessages({library(data.table); library(ggplot2); library(grid)})
find <- function(f) f[file.exists(f)][1]
source(find(c("../R_analysis/pms5003_response.R", "../jpl-size-bias/pms5003_response.R"))); amb <- pms_model(D = exp(seq(log(0.05), log(12), length.out = 300)))   # the default grid stops at 0.15 um
w <- fread("wu_boor_city_values.csv"); jpl <- fread(find(c("../R_analysis/jpl_main_truncation.csv", "jpl_main_truncation.csv")))
blue <- "#1f4e79"; orange <- "#D55E00"; grey <- "#777777"
base <- theme_classic(9) + theme(axis.text = element_text(size = 8, colour = "black"), axis.title = element_text(size = 8.5), legend.text = element_text(size = 8),
  legend.title = element_blank(), legend.background = element_blank(), legend.key.height = unit(10, "pt"), legend.margin = margin(-4, 0, 0, 0), legend.box.spacing = unit(4, "pt"), plot.title = element_text(size = 9, face = "bold"), plot.margin = margin(4, 8, 4, 4))
r2 <- function(x, y) cor(log(x), log(y))^2
note <- function(x, y, lab, h = 0) annotate("text", x = x, y = y, label = lab, size = 8 / .pt, hjust = h, parse = grepl("R\\^2", lab))

d <- exp(seq(log(.1), log(2.5), length.out = 400))
curve <- rbind(data.table(d, r = amb$scattering(d) * eff_table1(d) * det_fig5(d), v = "Main version"), data.table(d, r = amb$scattering(d) * eff_eq16(d), v = "Equation 16"))
curve[, v := factor(v, c("Main version", "Equation 16"))]
a <- ggplot(curve, aes(d, r, colour = v, linetype = v)) + geom_line(linewidth = .8) + scale_x_log10(breaks = c(.1, .3, 1, 2.5)) + scale_colour_manual(values = c(blue, orange)) + scale_linetype_manual(values = c("solid", "22")) +
  annotate("segment", x = c(.1, .25), xend = c(.81, 2.5), y = c(5.5, 6.7), yend = c(5.5, 6.7), linewidth = .8) + note(.1, 5.95, "ASCENT, from 0.013") + note(.3, 7.15, "JPL") +
  labs(x = "Diameter (\u00b5m)", y = "Response per volume (1/\u00b5m)", title = "a") + base + theme(legend.position = "bottom", legend.direction = "vertical") + coord_cartesian(ylim = c(0, 7.4))

j <- jpl[data == "Filters, daily" & version == "Main (Fig. 5)"]; j[, y := factor(bias, c("ratio", "diff"), c("PurpleAir / filter", "PurpleAir \u2212 filter"))]
j[, u := factor(upper_um, c(.6, .81, 1, 2.5))]; pd <- position_dodge(.35)
b <- ggplot(j, aes(u, R2, colour = y, shape = y, group = y)) + geom_line(position = pd, linewidth = .5) + geom_pointrange(aes(ymin = R2_lo, ymax = R2_hi), position = pd, size = .3) + scale_colour_manual(values = c(blue, orange)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(x = "JPL: largest size used (\u00b5m)", y = expression(R^2 ~ "with response"), title = "b") + base + theme(legend.position = "bottom", legend.direction = "vertical")

m <- melt(w[, .(city, Volume = 100 * miss_v, Signal = 100 * (1 - seen))], id.vars = "city")
set.seed(1) # the points of panel C are spread at random
c3 <- ggplot(m, aes(variable, value)) + geom_boxplot(outlier.shape = NA, width = .5, colour = blue, fill = "#C9DDF0") + geom_jitter(width = .12, size = .9, alpha = .6) + scale_y_continuous(limits = c(0, 65), expand = c(0, 0)) +
  labs(x = "36 cities", y = "Above 0.81 \u00b5m (%)", title = "c") + base

d4 <- ggplot(w, aes(main_cut, main_full)) + geom_abline(linetype = "22", colour = grey) + geom_point(size = 1.3, colour = blue) + scale_x_log10(limits = c(.35, 3.6), breaks = c(.5, 1, 2, 3)) + scale_y_log10(limits = c(.35, 3.6), breaks = c(.5, 1, 2, 3)) +
  note(.4, 3.2, sprintf("R^2 == '%.2f'", r2(w$main_cut, w$main_full))) + labs(x = "Response, cut at 0.81 \u00b5m", y = "Response, to 2.5 \u00b5m", title = "d") + base
sc <- function(x, y, xl, yl, t) ggplot(data.table(x = 100 * (1 - x), y), aes(x, y)) + geom_point(size = 1.3, colour = blue) + scale_y_log10(limits = c(.35, 4.5), breaks = c(.5, 1, 2, 4)) + scale_x_continuous(limits = c(0, 65)) +
  note(62, 4.1, sprintf("R^2 == '%.2f'", r2(x, y)), 1) + labs(x = xl, y = yl, title = t) + base
e <- sc(w$keep25, w$from25, "Volume above 1 \u00b5m (%),\nsizes from 0.25 \u00b5m", "Response, 0.25 to 2.5 \u00b5m", "e"); f <- sc(w$keep1, w$main_full, "Volume above 1 \u00b5m (%),\nsizes from 0.056 \u00b5m", "Response, to 2.5 \u00b5m", "f")

draw <- function() { grid.newpage(); pushViewport(viewport(layout = grid.layout(2, 3, heights = c(1.2, 1)))); P <- lapply(list(a, b, c3, d4, e, f), ggplotGrob)
  for (r in 1:2) { k <- (r - 1) * 3 + 1:3; h <- do.call(unit.pmax, lapply(P[k], `[[`, "heights")); for (q in 1:3) { P[[k[q]]]$heights <- h; pushViewport(viewport(layout.pos.row = r, layout.pos.col = q)); grid.draw(P[[k[q]]]); popViewport() } } }
png("wu_boor_figure2.png", 7, 5.6, units = "in", res = 400, type = "cairo"); draw(); invisible(dev.off())
cairo_pdf("wu_boor_figure2.pdf", 7, 5.6); draw(); invisible(dev.off())
cat("Medians, percent above 0.81 um: volume", round(100 * median(w$miss_v), 1), " signal", round(100 * median(1 - w$seen), 1), "\nR2 d, e, f:", round(c(r2(w$main_cut, w$main_full), r2(w$keep25, w$from25), r2(w$keep1, w$main_full)), 3), "\n")
