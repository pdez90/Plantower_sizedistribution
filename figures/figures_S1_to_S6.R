# Figures S1, S2, S3, S4 and S6 of the paper (version 6.6.3). Every value is read from existing output tables; no model is refitted.
# Run in a folder holding the CSV files named below and pms5003_response.R:  LC_ALL=C.UTF-8 Rscript figures_S1_to_S6.R
suppressMessages({library(data.table); library(ggplot2); library(grid)})
source("pms5003_response.R")
BL <- "#1f4e79"; OR <- "#D55E00"; GY <- "grey35"; mu3 <- "(\u00b5g/m\u00b3)"
mn <- function(v) sub("-", "\u2212", format(v, trim = TRUE, drop0trailing = FALSE))
TH <- theme_bw(9) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), axis.text = element_text(size = 8, colour = "black"), axis.title = element_text(size = 8.5),
  legend.text = element_text(size = 8), legend.title = element_text(size = 8.5), plot.title = element_text(size = 9.5), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
save <- function(f, P, w, h, lay, wd = NULL, ht = NULL) { png(f, w, h, units = "in", res = 400, type = "cairo"); grid.newpage()
  pushViewport(viewport(layout = grid.layout(nrow(lay), ncol(lay), widths = unit(if (is.null(wd)) rep(1, ncol(lay)) else wd, "null"), heights = unit(if (is.null(ht)) rep(1, nrow(lay)) else ht, "null"))))
  for (k in seq_along(P)) { i <- which(lay == k, arr.ind = TRUE); pushViewport(viewport(layout.pos.row = range(i[, 1])[1]:range(i[, 1])[2], layout.pos.col = range(i[, 2])[1]:range(i[, 2])[2])); grid.draw(if (inherits(P[[k]], "ggplot")) ggplotGrob(P[[k]]) else P[[k]]); popViewport() }
  invisible(dev.off()) }
S3 <- c("Rubidoux", "LookRock", "SouthDeKalb"); NM <- c(Rubidoux = "Rubidoux", LookRock = "Look Rock", SouthDeKalb = "South DeKalb", Mean = "Mean of three stations")
MM <- c("+ size" = "M2: size-augmented model", "+ composition" = "M3: composition-augmented model", "+ both" = "M4: combined model")
CO <- setNames(c(OR, BL, GY), MM); SHP <- setNames(c(16, 17, 15), MM)

## Response function table and Figure S6
amb <- pms_model(D = exp(seq(log(0.05), log(12), length.out = 400)))
W1 <- "Figure 5-informed response (primary)"; W2 <- "Equation 16-based response"
d <- exp(seq(log(.1), log(2.5), length.out = 500))
cv <- rbind(data.table(d, r = amb$scattering(d) * eff_table1(d) * det_fig5(d), v = W1), data.table(d, r = amb$scattering(d) * eff_eq16(d), v = W2))[, v := factor(v, c(W1, W2))]
p2a <- ggplot(cv, aes(d, r, colour = v, linetype = v)) + annotate("segment", x = c(.1, .25), xend = c(.81, 2.5), y = c(5.4, 6.5), yend = c(5.4, 6.5), linewidth = 1, colour = "grey45") + annotate("text", x = c(.1, .25), y = c(5.8, 6.9), label = c("ASCENT SMPS (from 0.013 \u00b5m)", "JPL GRIMM"), hjust = 0, size = 2.8) +
  geom_line(linewidth = .8) + scale_x_log10(breaks = c(.1, .2, .3, .5, 1, 2.5)) + scale_colour_manual(values = c(BL, OR)) + scale_linetype_manual(values = c("solid", "22")) + scale_y_continuous(limits = c(0, 7.1), breaks = 0:5) +
  labs(x = "Particle diameter (\u00b5m)", y = "Optical response per particle volume (\u00b5m\u207b\u00b9)", colour = NULL, linetype = NULL, title = "A  Optical response functions of the PMS5003") + TH + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
v <- fread("04_versions_r2.csv")[site %in% S3 & measure %in% c("V3", "V1", "mmd", "smd")]
lm4 <- c(V3 = "R, Figure 5-informed response (primary)", V1 = "R, Equation 16-based response", mmd = "Mass median diameter", smd = "Sauter mean diameter")
v[, m := factor(lm4[measure], lm4)]; v[, y := 4 - match(site, S3) + c(.27, .09, -.09, -.27)[as.integer(m)]]
p2b <- ggplot(v, aes(R2, y, colour = m, shape = m)) + geom_linerange(aes(xmin = R2_lo, xmax = R2_hi), linewidth = .6) + geom_point(size = 2, fill = "white") + scale_colour_manual(values = c(BL, OR, "grey45", "grey45")) + scale_shape_manual(values = c(16, 21, 17, 0)) +
  scale_y_continuous(breaks = 3:1, labels = paste0(NM[S3], "\n(", c(311, 218, 261), " days)"), limits = c(.5, 3.5)) + scale_x_continuous(limits = c(0, .75), expand = expansion(c(.01, .02))) + labs(x = "Variation in daily PurpleAir/reference ratio explained (R\u00b2)", y = NULL, colour = NULL, shape = NULL, title = "B  Association with PurpleAir/reference ratio") + TH + guides(colour = guide_legend(nrow = 4), shape = guide_legend(nrow = 4))
ga <- ggplotGrob(p2a); gb <- ggplotGrob(p2b); ga$heights <- gb$heights <- unit.pmax(ga$heights, gb$heights)
save("figureS6.png", list(ga, gb), 7, 3.9, matrix(1:2, 1), c(1, 1.1))
tb <- c(.10, .15, .20, .22, .24, .25, .26, .28, .30, .35, .40, .50, .60, .70, .80, 1, 1.5, 2, 2.5)
RT <- data.table(D = tb, scat = amb$scattering(tb), size = eff_table1(tb), det = det_fig5(tb))[, `:=`(prim = scat * size * det, sz3 = eff_eq16(D))][, `:=`(alt = scat * sz3, mec = prim / 1.77)]
fwrite(RT, "response_function_table.csv"); print(RT[, lapply(.SD, signif, 3)])

## Figure S1. A to D: intervals with all models fitted again in every resample of weeks
CC <- fread("fu_C_paired_intervals.csv")[, `:=`(lo = refit_lo, hi = refit_hi)]; g <- copy(CC)[, `:=`(m = factor(MM[added], MM), y = 5 - match(site, c(S3, "Mean")))][, y := y + c(.24, 0, -.24)[as.integer(m)]]
pan <- function(q, t, xl, lim, ttl, br = waiver()) { dd <- g[question == q & test == t]; off <- dd[lo < lim[1]]; on <- dd[lo >= lim[1]]; stopifnot(on$hi <= lim[2])
  p <- ggplot(on, aes(change, y, colour = m, shape = m)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = .5, ymax = 1.5, fill = "grey93") + geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .6) + geom_point(size = 1.8) +
    scale_colour_manual(values = CO, drop = FALSE) + scale_shape_manual(values = SHP, drop = FALSE) + scale_y_continuous(breaks = 4:1, labels = NM, limits = c(.5, 4.5), expand = c(0, 0)) + scale_x_continuous(limits = lim, expand = expansion(mult = .03), breaks = br, labels = mn) + labs(x = xl, y = NULL, title = ttl, colour = NULL, shape = NULL) + TH
  if (nrow(off)) p <- p + geom_segment(data = off, aes(x = lim[1] + .1 * diff(lim), xend = lim[1], yend = y), arrow = arrow(length = unit(1.6, "mm")), linewidth = .6, show.legend = FALSE) + geom_text(data = off, aes(x = lim[1] + .12 * diff(lim), label = gsub("-", "\u2212", sprintf("%.1f (%.1f, %.1f)", change, lo, hi))), hjust = 0, size = 2.8, show.legend = FALSE)
  p }
Mh <- "Months held out"; Sh <- "Site held out"
P3 <- list(pan("Explain", Mh, "Increase in predictive R\u00b2 relative to M1", c(-.13, .42), "A  Measurement bias, months excluded"), pan("Explain", Sh, "Increase in predictive R\u00b2 relative to M1", c(-5, .65), "B  Measurement bias, stations excluded"),
  pan("Calibrate", Mh, paste("Reduction in MAE relative to M1", mu3), c(-.51, .16), "C  Calibration, temporal transferability"), pan("Calibrate", Sh, paste("Reduction in MAE relative to M1", mu3), c(-1.15, .22), "D  Calibration, geographic transferability"))
leg <- function(p) { x <- ggplotGrob(p); x$grobs[[which(grepl("guide-box", x$layout$name) & !vapply(x$grobs, inherits, NA, "zeroGrob"))[1]]] }
gt <- lapply(P3, function(p) ggplotGrob(p + theme(legend.position = "none"))); wd <- do.call(unit.pmax, lapply(gt, `[[`, "widths")); gt <- lapply(gt, function(a) { a$widths <- wd; a })
## Figure S1E, F and Figure S3: both analyses on the log error scale
G <- fread("connect_gains.csv")[set == "Main, V3" & from == "Weather" & test != "Fit"][, `:=`(m = factor(MM[to], MM), y = 5 - match(site, c(S3, "Mean")))][, y := y + c(.24, 0, -.24)[as.integer(m)]]
logp <- function(q, t, lim, ttl) ggplot(G[question == q & test == t], aes(100 * cut, y, colour = m, shape = m)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = .5, ymax = 1.5, fill = "grey93") + geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) + geom_linerange(aes(xmin = 100 * lo, xmax = 100 * hi), linewidth = .6) + geom_point(size = 1.8) + scale_colour_manual(values = CO) + scale_shape_manual(values = SHP) +
  scale_y_continuous(breaks = 4:1, labels = NM, limits = c(.5, 4.5), expand = c(0, 0)) + scale_x_continuous(limits = lim, labels = mn, expand = expansion(mult = .03)) + labs(x = "Reduction in log RMSE relative to M1 (\u00d7100)", y = NULL, colour = NULL, shape = NULL, title = ttl) + TH
P3 <- c(P3, list(logp("Explain", Mh, c(-2.5, 7.6), "E  Measurement bias, common metric"), logp("Calibrate", Mh, c(-2.5, 7.6), "F  Calibration, common metric")))
gt <- lapply(P3, function(p) ggplotGrob(p + theme(legend.position = "none"))); wd <- do.call(unit.pmax, lapply(gt, `[[`, "widths")); gt <- lapply(gt, function(a) { a$widths <- wd; a })
save("figureS1.png", c(gt, list(leg(P3[[1]]))), 7.2, 8.2, rbind(1:2, 3:4, 5:6, c(7, 7)), NULL, c(1, 1, 1, .13))
gs <- lapply(list(logp("Explain", Sh, c(-86, 11), "A  Measurement bias, stations excluded"), logp("Calibrate", Sh, c(-86, 11), "B  Calibration, stations excluded")), function(p) ggplotGrob(p + theme(legend.position = "none")))
save("figureS3.png", c(gs, list(leg(P3[[1]]))), 7.2, 3.1, rbind(1:2, c(3, 3)), NULL, c(1, .13))

## Figure S2
C4 <- fread("fig_components.csv")[version == "V3"][, y := 4 - match(site, S3)]
xs <- scale_x_continuous(limits = c(-.55, .47), labels = function(v) mn(sprintf("%.2f", v))); ys <- scale_y_continuous(breaks = 3:1, labels = NM[S3], limits = c(.5, 3.5))
a4 <- C4[part %in% c("sensor", "assoc")][, `:=`(p = factor(part, c("sensor", "assoc"), c("Size-dependent optical sensitivity", "Covariation with ambient PM\u2082.\u2085")), yy = y + fifelse(part == "sensor", .16, -.16))]
pA <- ggplot(a4, aes(est, yy, colour = p, shape = p)) + geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .7) + geom_point(size = 2.2) + scale_colour_manual(values = c(BL, OR)) + scale_shape_manual(values = c(16, 17)) + xs + ys + labs(x = "Contribution to calibration coefficient", y = NULL, colour = NULL, shape = NULL, title = "A  Two contributions") + TH + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
pB <- ggplot(C4[part == "net"], aes(est, y)) + geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .7, colour = GY) + geom_point(size = 2.4, shape = 15, colour = GY) + xs + ys + labs(x = "Net calibration coefficient", y = NULL, title = "B  Net coefficient") + TH
rn <- c("Idealized, error-free" = "Idealized optical response, error-free measurements", "removed" = "Idealized, association between R and PM\u2082.\u2085 removed", "omitted" = "Idealized, particles above 0.81 \u00b5m omitted from R", "aerosol" = "Idealized, assumed errors in size and composition data", "reference" = "Idealized, 10% error in reference PM\u2082.\u2085", "combined" = "Combined: omitted particles, aerosol and reference errors", "observed sensitivity" = "Optical sensitivity as observed at each station, error-free", "Observed" = "Observed")
key <- c("Published response, all measured" = "Idealized, error-free", "  but particles above 0.81 \u00b5m missed" = "omitted", "  but noisy size and composition data" = "aerosol", "  but 10% reference noise" = "reference", "  with all three limits" = "combined", "Response fitted at each site" = "observed sensitivity", "Observed" = "Observed")
C1 <- fread("fig4_panel_c.csv", strip.white = FALSE)[row %in% names(key)][, .(k = key[row], est, lo, hi, version)]
XS <- fread("fig_extra_simulations.csv")[case == "Theory, link to PM2.5 removed" & stat == "MAE cut, mean", .(k = "removed", est = median, lo, hi, version)]; stopifnot(nrow(XS) == 2)
C1 <- rbind(C1, XS); C1[, `:=`(yy = 9 - match(k, names(rn)) + fifelse(version == "V3", .15, -.15), vv = factor(version, c("V3", "V1"), c("Figure 5-informed response (primary)", "Equation 16-based response")))]; stopifnot(nrow(C1) == 16)
pC <- ggplot(C1, aes(est, yy, shape = vv, colour = vv)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = .5, ymax = 1.5, fill = "grey92") + geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .6) + geom_point(size = 2, fill = "white") + scale_shape_manual(values = c(16, 21)) + scale_colour_manual(values = c(BL, OR)) +
  scale_y_continuous(breaks = 8:1, labels = rn, limits = c(.5, 8.5), expand = c(0, 0)) + scale_x_continuous(labels = function(v) mn(sprintf("%.1f", v))) + labs(x = paste("Reduction in calibration MAE from adding modeled optical response", mu3), y = NULL, shape = NULL, colour = NULL, title = "C  Simulated and observed reduction in MAE, excluded months") + TH + theme(axis.text.y = element_text(hjust = 0), plot.margin = margin(5, 9, 5, 5), plot.title.position = "plot")
gA <- ggplotGrob(pA); gB <- ggplotGrob(pB); gB$heights <- gA$heights
save("figureS2.png", list(gA, gB, ggplotGrob(pC)), 7.2, 6.3, rbind(1:2, c(3, 3)), NULL, c(1, 1.45))

## Figure S4: size limits at JPL and in 36 cities
w <- fread("wu_boor_city_values.csv"); jpl <- fread("jpl_diameter_scenarios.csv"); r2 <- function(x, y) cor(log(x), log(y))^2; T2 <- TH + theme(panel.grid = element_blank(), panel.grid.major = element_blank())
note <- function(x, y, lab, h = 0) annotate("text", x = x, y = y, label = lab, size = 2.8, hjust = h)
j <- jpl[data == "Filters, daily" & scenario %in% c("As reported", "Mie, 1.52+0.002i")]; j[, u := (scenario != "As reported") * 2 + ifelse(top == "2.5 physical", 1, 2)]; j[, y := factor(bias, c("ratio", "diff"), c("PurpleAir / filter", "PurpleAir \u2212 filter"))]; pd <- position_dodge(.4)
b <- ggplot(j, aes(u, change, colour = y, shape = y)) + geom_hline(yintercept = 0, linetype = "22", colour = "grey45") + geom_vline(xintercept = 2.5, colour = "grey70", linewidth = .3) + geom_pointrange(aes(ymin = change_lo, ymax = change_hi), position = pd, size = .3) + scale_colour_manual(values = c(BL, OR)) + note(1.5, .45, "Reported", .5) + note(3.5, .45, "Converted", .5) +
  scale_y_continuous(limits = c(-.6, .5), breaks = seq(-.6, .4, .2), labels = function(v) mn(sprintf("%.1f", v))) + scale_x_continuous(breaks = 1:4, labels = c("2.5", "1.9", "2.5", "1.9"), limits = c(.5, 4.5)) + labs(x = "Upper size limit at JPL (\u00b5m)", y = "Change in R\u00b2 after truncation", title = "A", colour = NULL, shape = NULL) + T2 + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
m <- melt(w[, .(city, Volume = 100 * miss_v, Signal = 100 * (1 - seen))], id.vars = "city"); set.seed(1)
c3 <- ggplot(m, aes(variable, value)) + geom_boxplot(outlier.shape = NA, width = .5, colour = BL, fill = "#C9DDF0") + geom_jitter(width = .12, size = .9, alpha = .6) + scale_x_discrete(labels = c("Particle\nvolume", "Modeled\nsignal")) + scale_y_continuous(limits = c(0, 65), expand = c(0, 0)) + labs(x = NULL, y = "Fraction above 0.81 \u00b5m (%)", title = "B") + T2
d4 <- ggplot(w, aes(main_cut, main_full)) + geom_abline(linetype = "22", colour = "grey45") + geom_point(size = 1.3, colour = BL) + scale_x_log10(limits = c(.35, 3.6), breaks = c(.5, 1, 2, 3)) + scale_y_log10(limits = c(.35, 3.6), breaks = c(.5, 1, 2, 3)) + note(.37, 3.2, sprintf("R\u00b2 = %.2f", r2(w$main_cut, w$main_full))) + labs(x = "R, truncated at 0.81 \u00b5m (\u00b5m\u207b\u00b9)", y = "R, all sizes to 2.5 \u00b5m (\u00b5m\u207b\u00b9)", title = "C") + T2
sc <- function(x, y, xl, yl, t) ggplot(data.table(x = 100 * (1 - x), y), aes(x, y)) + geom_point(size = 1.3, colour = BL) + scale_y_log10(limits = c(.35, 4.5), breaks = c(.5, 1, 2, 4)) + scale_x_continuous(limits = c(0, 66)) + note(64, 4.1, sprintf("R\u00b2 = %.2f", cor(1 - x, log(y))^2), 1) + labs(x = xl, y = yl, title = t) + T2
e <- sc(w$keep25, w$from25, "Volume fraction above 1 \u00b5m (%), from 0.25 \u00b5m", "R, 0.25-2.5 \u00b5m (\u00b5m\u207b\u00b9)", "D"); f <- sc(w$keep1, w$main_full, "Volume fraction above 1 \u00b5m (%), from 0.056 \u00b5m", "R, 0.056-2.5 \u00b5m (\u00b5m\u207b\u00b9)", "E")
save("figureS4.png", list(b, c3, d4, e, f), 7.2, 5.8, rbind(c(1, 1, 2, 2, 3, 3), c(4, 4, 4, 5, 5, 5)), NULL, c(1.1, 1))
