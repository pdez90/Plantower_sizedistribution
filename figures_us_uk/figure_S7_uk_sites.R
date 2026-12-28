# Figure S7 of the paper. figures_4_5_S8.R reads its values too.
# Reads result tables written by the Manchester, London and Table Mountain analyses.
# Run in this folder, after the Manchester, London and Table Mountain stages: Rscript figure_S7_uk_sites.R
library(data.table); library(ggplot2)
a <- commandArgs(TRUE)
root <- if (length(a) >= 1) a[1] else ".."
out  <- if (length(a) >= 2) a[2] else "."
man <- file.path(root, "manchester")
lon <- file.path(root, "london")
tmt <- file.path(root, "table_mountain/output")

# 1. London: change in error when the attenuation is removed (not in the London tables).
# Same method as 3_london_test.R: ln(PurpleAir) on ln(predictor), RH, RH^2 and temperature,
# calendar months left out in turn, weeks resampled 2000 times with fixed predictions.
L <- fread(file.path(lon, "london_daily_analysis.csv"))
lomo <- function(d, y, xs) { X <- as.matrix(cbind(1, d[, ..xs])); e <- numeric(nrow(d))
  for (m in unique(d$mon)) { i <- d$mon == m; b <- qr.coef(qr(X[!i, , drop = FALSE]), y[!i]); e[i] <- y[i] - X[i, , drop = FALSE] %*% b }; e }
err <- function(p) { z <- copy(L); z[, q := log(get(p))]; lomo(z, log(z$pa), c("q", "rh", "rh2", "temp")) }
E <- cbind(fig5 = err("fig5"), noatt = err("fig5_noatt"))
set.seed(1); g <- split(seq_len(nrow(L)), L$wk)
B <- t(replicate(2000, { i <- unlist(g[sample.int(length(g), replace = TRUE)]); sqrt(colMeans(E[i, , drop = FALSE]^2)) }))
lond <- c(diff = unname(sqrt(mean(E[, "noatt"]^2)) - sqrt(mean(E[, "fig5"]^2))),
          quantile(B[, "noatt"] - B[, "fig5"], c(.025, .975)))
cat("London, no attenuation minus default optical model, RMSE:", round(lond, 4), "\n")

# 2. Collect the values.
pb <- fread(file.path(man, "manchester_period_boundary.csv"))
at <- fread(file.path(man, "manchester_attenuation_strength.csv"))
vc <- fread(file.path(man, "manchester_volume_cutoffs.csv"))
lm_ <- fread(file.path(lon, "london_main_results.csv"))
tm <- fread(file.path(tmt, "purpleair_predictors.csv"))[days == "primary" & outcome == "pa"]
tp <- fread(file.path(tmt, "paired_differences.csv"))[check == "primary" & outcome == "pa" & A == "fig5" & B == "Sonly"]

rows <- list()
add <- function(site, days, v05, fig5, noatt, eq16, d, lo, hi)
  rows[[length(rows) + 1]] <<- data.table(site, days, v05, fig5, noatt, eq16, d, lo, hi)
f <- at[sizes == "FIDAS as reported, 815 days"]
add("Manchester, optical sizes to 2.5 µm", 815, vc[cut == 0.5, R2_B], f$R2_a1, f$R2_a0, f$R2_eq16,
    -f$rmse_a1_minus_selected, -f$hi, -f$lo)
# Outdoor weather and the 24 August 2021 boundary, as in the attenuation analysis.
s <- pb[sizes == "SMPS alone, 0.0166 to 0.604 um"]
for (p in c("To 31 Aug 2020", "1 Sep 2020 to 23 Aug 2021", "From 24 Aug 2021")) {
  r <- s[period == p]
  lab <- c("Manchester, mobility sizes, to Aug 2020", "Manchester, mobility sizes, Sep 2020 to Aug 2021",
           "Manchester, mobility sizes, from 24 Aug 2021")[match(p, c("To 31 Aug 2020", "1 Sep 2020 to 23 Aug 2021", "From 24 Aug 2021"))]
  add(lab, r$days, r$R2_V05, r$R2_fig5, r$R2_noatt, r$R2_eq16, r$noatt_minus_fig5, r$lo1, r$hi1)
}
l <- lm_[case == "London"]; gl <- function(p) l[predictor == p, R2]
add("London, mobility sizes", 484, gl("Volume below 0.5 um"), gl("Signal, Figure 5"),
    gl("Signal, Figure 5, no attenuation below 0.30 um"), gl("Signal, Equation 16"), lond[1], lond[2], lond[3])
gt <- function(p) tm[predictor == p, R2]
add("Table Mountain, mobility sizes", 227, gt("v05"), gt("fig5"), gt("Sonly"), gt("eq16"),
    -tp$RMSE_A_minus_B, -tp$hi, -tp$lo)
D <- rbindlist(rows)
fwrite(D, file.path(out, "figure_S7_values.csv"))
print(D[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])

# Shows: Prediction of daily PurpleAir PM2.5 in excluded months at Manchester, London and Table Mountain:
# dot plot, six datasets down, (A) R2 for four predictors, (B) change in RMSE when the attenuation is removed, with 95% CI.
# Methods:
# 1. Values are read from the result tables of the three analyses (months left out in turn).
# 2. Predictors: particle volume below 0.5 µm, signal of the default optical model, the same without attenuation below 0.30 µm, Equation 16-based signal.
# 3. Panel B is RMSE of ln(PurpleAir PM2.5) without attenuation minus with attenuation; intervals resample weeks.
# 4. The London interval is computed in this script; all others are read from the tables.
D[, lab := factor(paste0(site, " (", days, " days)"), levels = rev(paste0(site, " (", days, " days)")))]
A <- melt(D, id.vars = "lab", measure.vars = c("v05", "fig5", "noatt", "eq16"))
nm <- c(v05 = "Particle volume below 0.5 µm", fig5 = "Default response",
        noatt = "Without small-particle attenuation", eq16 = "Equation 16-based response")
A[, Predictor := factor(nm[as.character(variable)], levels = nm)]
A[, panel := "(A) Variation explained (R²)"]
Bd <- D[, .(lab, value = d, lo, hi, panel = "(B) Change in error without attenuation")]
th <- theme_classic(base_size = 9, base_family = "sans") +
  theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, size = 9),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8),
        axis.text = element_text(size = 7.5, colour = "black"), axis.title.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3), plot.margin = margin(4, 8, 2, 4))
pA <- ggplot(A, aes(value, lab, shape = Predictor, colour = Predictor)) + geom_point(size = 2.2, stroke = 0.8) +
  scale_shape_manual(values = c(4, 16, 1, 17)) +
  scale_colour_manual(values = c("#6B6B6B", "#C1440E", "#C1440E", "#1F5A99")) +
  scale_x_continuous(limits = c(0.6, 1), breaks = seq(0.6, 1, 0.1)) +
  labs(x = "R² in excluded months", title = "(A) Variation explained") + th +
  guides(shape = guide_legend(ncol = 1), colour = guide_legend(ncol = 1))
pB <- ggplot(Bd, aes(value, lab)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.4) + geom_point(size = 2, colour = "#C1440E") + scale_x_continuous(breaks = c(-0.10, -0.05, 0)) +
  labs(x = "Change in RMSE", title = "(B) Attenuation removed") +
  th + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
png(file.path(out, "figureS7.png"), width = 7.2, height = 4.3, units = "in", res = 400)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = c(0.68, 0.32))))
print(pA + theme(plot.title = element_text(size = 9)), vp = grid::viewport(layout.pos.col = 1))
print(pB + theme(plot.title = element_text(size = 9), legend.position = "none", plot.margin = margin(4, 8, 91, 0)), vp = grid::viewport(layout.pos.col = 2))
dev.off()
