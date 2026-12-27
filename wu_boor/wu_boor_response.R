# How much does ASCENT's 0.81 um limit matter? A sensitivity experiment with the urban size
# distributions of Wu and Boor (2021), https://doi.org/10.5194/acp-21-8883-2021
# Run in this folder after wu_boor_parse.R:   Rscript wu_boor_response.R
# No PurpleAir measurements are used. Diameters are the authors' mobility diameters
# (optical diameters in Table S5), in um here.
suppressMessages({library(data.table); library(ggplot2)}); set.seed(1); options(width = 200)
LO <- 0.056; CUT <- 0.81; TOP <- 2.5; B <- 2000

# ---- Response of the PMS5003 per unit particle volume -----------------------------------
find <- function(f) { f <- f[file.exists(f)]; if (length(f)) f[1] else NA }
jpl <- find(c("../pms5003_response.R", "../R_analysis/pms5003_response.R", "../jpl-size-bias/pms5003_response.R"))
asc <- find("../ascent_purpleair/mechanism/scripts/response_curves.R")
source(jpl); amb <- pms_model(D = exp(seq(log(0.05), log(12), length.out = 300)))   # the default grid stops at 0.15 um
RESP <- list(main = function(d) amb$scattering(d) * eff_table1(d) * det_fig5(d),   # Table 1 x Fig. 5 drop
             eq16 = function(d) amb$scattering(d) * eff_eq16(d),                   # Eq. 16, no drop
             fig7 = function(d) amb$scattering(d) * eff_eq16(d) * det_fig7(d))     # Eq. 16, Fig. 7 limit
if (!is.na(asc)) { E <- new.env(); sys.source(asc, E); dd <- exp(seq(log(.21), log(2.5), length.out = 200))
  a <- E$response_curve(dd, "V3"); b <- RESP$main(dd)
  cat("Main curve against the ASCENT file, largest relative difference 0.21 to 2.5 um:", signif(max(abs(a / b - 1)), 2), "\n") }

# ---- Effective density, read off Figure 2 of the paper (g/cm3; from = lower edge in nm) ---
RHO <- list(
  A = data.frame(from = c(0, 10, 74, 101, 161, 320, 342, 358, 411, 450, 560, 1000, 1800, 3200),
                 rho = c(1.565, 1.43, 1.46, 1.43, 1.45, 1.58, 1.60, 1.62, 1.72, 1.885, 1.75, 1.655, 1.38, 1.5)),
  B = data.frame(from = c(0, 10, 57, 153, 162, 169, 175, 262, 295, 351, 368, 400, 2500),
                 rho = c(1.565, 1.36, 1.41, 1.38, 1.35, 1.32, 1.25, 1.58, 1.56, 1.53, 1.50, 1.65, 1.5)),
  C = data.frame(from = c(0, 10, 47, 82, 87, 124, 135, 176, 204, 264, 300, 370, 405, 464, 1000),
                 rho = c(1.565, 1.07, 1.28, 1.26, 1.21, 0.95, 0.92, 0.84, 0.86, 0.71, 0.69, 0.59, 0.31, 1.48, 1.5)))
rho_fun <- function(g, d) if (g == "const") rep(1.65, length(d)) else with(RHO[[g]], rho[findInterval(d * 1000, from)])

# ---- Rebuild each distribution on one fine grid -----------------------------------------
rows <- fread("wu_boor_rows.csv"); modes <- fread("wu_boor_modes.csv")
modes[id == rows[city == "Bamako", id] & sigma == 219, sigma := 2.19]      # the supplement figure gives 2.19
rows[city == "Bamako", note := "sigma 219 in Table S6 is 2.19 in the supplement figure"]
rows[, study := paste(city, reference, sep = " | ")]
rows[, group := fifelse(grepl("^CHN", country), "A", fifelse(site %in% c("TR", "TR/CC", "CC"), "C",
        fifelse(region %in% c("EU", "NAAN") | country %in% c("JPN", "KOR"), "B", "A")))]
h <- 0.005; g <- exp(seq(log(LO) + h / 2, log(TOP), by = h))              # midpoints, even in ln d
dens <- function(i, q, d = g) { m <- modes[id == i & quantity == q]; out <- numeric(length(d))   # d(amount)/d ln d
  for (k in seq_len(nrow(m))) out <- out + m$amount[k] * dnorm(log(d * 1000), log(m$d_nm[k]), log(m$sigma[k])); out }
vol_from_n <- function(i, d = g) dens(i, "N", d) * pi / 6 * d^3
build <- function(i) { r <- rows[id == i]; rho <- rho_fun(r$group, g)
  if (r$table == 6) return(list(v = dens(i, "V"), m = dens(i, "M"), lo = r$lo1, hi = r$hi1, gap = 1, step = NA))
  V2 <- function(d = g) if (r$table == 4) dens(i, "V", d) else dens(i, "M", d) / 1.65
  whole <- is.na(r$lo1) || r$lo2 <= 100                                     # second technique covers it all
  j <- r$lo2 / 1000; up <- if (whole) rep(TRUE, length(g)) else g >= j
  v <- V2(); if (!whole) v[!up] <- vol_from_n(i)[!up]
  m <- if (r$table == 4) dens(i, "M") else V2() * 1.65; m[!up] <- (vol_from_n(i) * rho)[!up]
  list(v = v, m = m, lo = if (whole) r$lo2 else r$lo1, hi = r$hi2, gap = if (whole) 1 else r$lo2 / r$hi1,
       step = if (whole) NA else V2(j) / vol_from_n(i, j)) }
wmed <- function(w, d = g) d[which(cumsum(w) >= sum(w) / 2)[1]]
R <- lapply(RESP, function(f) f(g))
measure <- function(v, m, lo, top = TOP, cut = CUT) {
  on <- g >= lo & g < top; v <- v * on; m <- m * on; s <- g < cut; one <- g < 1
  c(list(v = sum(v) * h, m = sum(m) * h, miss_v = 1 - sum(v[s]) / sum(v), miss_m = 1 - sum(m[s]) / sum(m),
         gt1_v = 1 - sum(v[one]) / sum(v), keep1 = sum(v[one]) / sum(v), gt1_m = 1 - sum(m[one]) / sum(m),
         vmd = wmed(v), smd = sum(v) / sum(v / g), mmd = wmed(m), vmd_cut = wmed(v[s], g[s]), smd_cut = sum(v[s]) / sum(v[s] / g[s])),
    setNames(lapply(R, function(k) sum(k * v) / sum(v)), paste0(names(R), "_full")),
    setNames(lapply(R, function(k) sum((k * v)[s]) / sum(v[s])), paste0(names(R), "_cut")),
    list(main_above = sum((R$main * v)[!s]) / sum(v[!s]), seen = sum((R$main * v)[s]) / sum(R$main * v))) }

ids <- rows[table > 3, id]; built <- lapply(ids, build); names(built) <- ids
d <- rbindlist(lapply(as.character(ids), function(k) { b <- built[[k]]; b1 <- as.data.table(measure(b$v, b$m, b$lo / 1000))
  cbind(rows[id == as.integer(k)], b1[, `:=`(lo = b$lo, hi = b$hi, gap = b$gap, step = b$step)]) }))
d[, rho_implied := m / v]
d[, use := fcase(lo > 100, "starts above 0.1 um", hi < 2500, "stops below 2.5 um", gap > 1.5, "gap between instruments",
                 !between(rho_implied, 1, 2), "volume and mass fits disagree", !is.na(step) & !between(step, 1/3, 3), "instruments disagree at the join",
                 default = "used")]
cat("\nDistributions extending above 1 um\n"); print(dcast(d, use ~ table, value.var = "id", fun.aggregate = length))
fwrite(d, "wu_boor_measures.csv"); u <- d[use == "used"]
cat("Used:", nrow(u), "distributions,", uniqueN(u$city), "cities,", uniqueN(u$study), "studies-by-city\n")
print(d[!use %in% c("used", "starts above 0.1 um"), .(table, city, reference, rho_implied = round(rho_implied, 2), step = signif(step, 2), use)])

# ---- 0. The three examples --------------------------------------------------------------
cat("\nPittsburgh, Fresno, Newark rows in Table S6: percent of fitted mass (M) and volume (V), 0.056 to 2.5 um\n")
print(u[table == 6 & city %in% c("Pittsburgh", "Fresno", "Newark"), .(city, reference, lo, hi, miss_mass = round(100 * miss_m, 1),
        above1_mass = round(100 * gt1_m, 1), miss_volume = round(100 * miss_v, 1), above1_volume = round(100 * gt1_v, 1))])

# ---- 1. Missing mass --------------------------------------------------------------------
by_city <- function(x, v) x[, lapply(.SD, function(z) exp(mean(log(z)))), by = .(region, city, study), .SDcols = v][
  , lapply(.SD, function(z) exp(mean(log(z)))), by = .(region, city), .SDcols = v]
q3 <- function(z) sprintf("%.0f (%.0f to %.0f)", 100 * median(z), 100 * quantile(z, .1), 100 * quantile(z, .9))
aero <- rbindlist(lapply(as.character(u$id), function(k) { b <- built[[k]]; r <- u[id == as.integer(k)]
  as.data.table(measure(b$v, b$m, b$lo / 1000, top = TOP / sqrt(1.65)))[, `:=`(region = r$region, city = r$city, study = r$study, id = r$id)] }))
miss <- function(x, lab) { w <- by_city(x, c("miss_m", "gt1_m", "seen")); w <- rbind(w, copy(w)[, region := "All"])
  w[, .(set = lab, cities = .N, missing_above_0.81 = q3(miss_m), above_1 = q3(gt1_m), signal_seen_below_0.81 = q3(seen)), by = region] }
m_tab <- rbind(miss(u, "all tables"), miss(u[table == 6], "impactors only"), miss(aero, "PM2.5 as aerodynamic 2.5 um"))
cat("\nPercent of mass up to 2.5 um, median city (10th to 90th percentile of cities)\n"); print(m_tab); fwrite(m_tab, "wu_boor_missing_mass.csv")

# ---- 2. What tracks the full response? Log scale, one value per city --------------------
V <- c("main_full", "main_cut", "eq16_full", "eq16_cut", "fig7_full", "fig7_cut", "vmd", "smd", "vmd_cut", "smd_cut", "gt1_v", "keep1", "miss_v", "main_above", "seen")
# City values are averages of logs. The share above 1 um enters every fit as log(share below 1 um), "keep1", averaged the same way
prep <- function(x) by_city(x, V)
# "curve" lets a single measure bend (adds its square), because the response rises and then falls with size
des <- function(w, xs, curve = FALSE) { X <- log(as.matrix(as.data.frame(w)[, xs, drop = FALSE])); if (curve) X <- cbind(X, scale(X, scale = FALSE)^2); cbind(1, X) }
fit2 <- function(X, Y) { e <- .lm.fit(X, Y)$residuals; 1 - sum(e^2) / sum((Y - mean(Y))^2) }
r2f <- function(w, y, xs, curve = FALSE) fit2(des(w, xs, curve), log(w[[y]]))
loo <- function(X, Y) { e <- .lm.fit(X, Y)$residuals / (1 - diag(X %*% solve(crossprod(X), t(X)))); n <- length(Y); 1 - sum(e^2) / sum(((Y - mean(Y)) * n / (n - 1))^2) }
boot <- function(n, f) quantile(replicate(B, f(sample(n, replace = TRUE))), c(.025, .975), names = FALSE)
one <- function(w, y, xs, lab, curve = FALSE) { X <- des(w, xs, curve); Y <- log(w[[y]]); q <- boot(nrow(w), function(i) fit2(X[i, , drop = FALSE], Y[i]))
  data.table(measure = lab, bends = curve, n = nrow(w), R2 = fit2(X, Y), lo = q[1], hi = q[2], left_out_city_R2 = loo(X, Y),
             typical_miss_pct = 100 * (exp(sd(.lm.fit(X, Y)$residuals)) - 1)) }
test <- function(w, k, lab) { y <- paste0(k, "_full"); L <- list(`Response, cut at 0.81 um` = paste0(k, "_cut"), `Share above 1 um` = "keep1",
    `Volume median diameter` = "vmd", `Sauter diameter` = "smd", `Median diameter, cut at 0.81` = "vmd_cut", `Sauter, cut at 0.81` = "smd_cut",
    `Cut response + share above 1 um` = c(paste0(k, "_cut"), "keep1"), `Median diameter + share` = c("vmd", "keep1"))
  rbind(rbindlist(lapply(names(L), function(n) one(w, y, L[[n]], n))), rbindlist(lapply(names(L)[1:6], function(n) one(w, y, L[[n]], n, TRUE))))[, `:=`(curve = k, set = lab)][] }
W <- prep(u)
t2 <- rbind(test(W, "main", "all tables"), test(W, "eq16", "all tables"), test(W, "fig7", "all tables"), test(prep(u[table == 6]), "main", "impactors only"))
cat("\nR2 with the full-range response (log scale, one value per city)\n")
print(t2[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)]); fwrite(t2, "wu_boor_metric_tests.csv")
paired <- function(w, a, b, curve = TRUE) { Y <- log(w$main_full); Xa <- des(w, a, curve && length(a) == 1); Xb <- des(w, b, curve && length(b) == 1)
  q <- boot(nrow(w), function(i) fit2(Xb[i, ], Y[i]) - fit2(Xa[i, ], Y[i]))
  data.table(a = paste(a, collapse = "+"), b = paste(b, collapse = "+"), b_minus_a = fit2(Xb, Y) - fit2(Xa, Y), lo = q[1], hi = q[2]) }
cat("\nPaired differences in R2, main curve\n"); pd <- rbind(paired(W, "main_cut", "keep1"), paired(W, "main_cut", "vmd"), paired(W, "main_cut", "smd"),
  paired(W, "keep1", c("main_cut", "keep1")), paired(W, "main_cut", c("main_cut", "keep1")), paired(W, "vmd", "smd"), paired(W, "keep1", "vmd"), paired(W, "main_cut", "keep1", FALSE)); print(pd); fwrite(pd, "wu_boor_paired.csv")

# Exact split: ln full = ln cut + ln(full / cut); the last term is what the size limit hides
split <- function(w) w[, { a <- log(main_cut); b <- log(main_full / main_cut); y <- a + b
  .(cities = .N, sd_full = sd(y), sd_cut = sd(a), sd_hidden = sd(b), share_from_cut = cov(a, y) / var(y), share_hidden = cov(b, y) / var(y), r_cut_hidden = cor(a, b),
    median_overstatement_pct = 100 * (median(main_cut / main_full) - 1), p10 = 100 * (quantile(main_cut / main_full, .1) - 1), p90 = 100 * (quantile(main_cut / main_full, .9) - 1)) }]
cat("\nWhere the city-to-city variation in the full response comes from\n"); s2 <- rbind(cbind(set = "all tables", split(W)), cbind(set = "impactors only", split(prep(u[table == 6])))); print(s2); fwrite(s2, "wu_boor_split.csv")
cat("\nCorrelations among measures (log)\n"); print(round(cor(log(W[, .(main_full, main_cut, eq16_full, keep1, vmd, smd, vmd_cut, smd_cut)])), 2))

# Leave out one city at a time: does any single city drive the main comparison?
inf <- W[, .(city, without_cut = sapply(1:.N, function(i) r2f(W[-i], "main_full", "main_cut")), without_share = sapply(1:.N, function(i) r2f(W[-i], "main_full", "keep1")),
             main_full, main_cut, vmd, gt1_v)][order(without_cut)]
fwrite(inf, "wu_boor_influence.csv"); cat("\nMost influential cities\n"); print(rbind(head(inf, 3), tail(inf, 3)))

# ---- 2b. JPL's optical counter starts at 0.25 um: does that make the share above 1 um look more important?
low <- rbindlist(lapply(as.character(u$id), function(k) { b <- built[[k]]; r <- u[id == as.integer(k)]; v <- b$v * (g >= b$lo / 1000)
  f <- g >= 0.25; data.table(region = r$region, city = r$city, study = r$study, truth = sum(R$main * v) / sum(v), from25 = sum((R$main * v)[f]) / sum(v[f]),
    keep25 = sum(v[f & g < 1]) / sum(v[f]), keep_all = sum(v[g < 1]) / sum(v), below25 = sum(v[!f]) / sum(v)) }))
lw <- by_city(low, c("truth", "from25", "keep25", "keep_all", "below25"))
j <- rbind(one(lw, "from25", "keep25", "Response from 0.25 um ~ share above 1 um (0.25 um up)"), one(lw, "truth", "keep25", "Full response ~ share above 1 um (0.25 um up)"),
           one(lw, "truth", "keep_all", "Full response ~ share above 1 um (all sizes)"), one(lw, "truth", "from25", "Full response ~ response from 0.25 um"))
cat("\nEffect of a 0.25 um lower limit. Volume below 0.25 um, percent:", q3(lw$below25), "\n"); print(j); fwrite(j, "wu_boor_lower_limit.csv")

fwrite(merge(W, lw[, .(city, from25, keep25, below25)], by = "city"), "wu_boor_city_values.csv")

# ---- 3. Regions -------------------------------------------------------------------------
reg <- W[, if (.N >= 4) .(cities = .N, full = exp(mean(log(main_full))), cut = exp(mean(log(main_cut))), overstated_pct = 100 * (exp(mean(log(main_cut / main_full))) - 1),
         sd_full = sd(log(main_full)), r2_cut = cor(log(main_full), log(main_cut))^2, r2_share = cor(log(main_full), log(keep1))^2, r2_vmd = cor(log(main_full), log(vmd))^2, r2_smd = cor(log(main_full), log(smd))^2), by = region]
cat("\nRegions with at least four cities\n"); print(reg); fwrite(reg, "wu_boor_regions.csv")

# ---- 4. Density: response per unit MASS under each density curve ------------------------
dn <- rbindlist(lapply(as.character(u$id), function(k) { b <- built[[k]]; on <- g >= b$lo / 1000; v <- b$v * on; r <- u[id == as.integer(k)]
  rbindlist(lapply(c("const", "A", "B", "C"), function(s) { m <- v * rho_fun(s, g); c1 <- g < CUT
    data.table(region = r$region, city = r$city, study = r$study, density = s, miss = 1 - sum(m[c1]) / sum(m), full = sum(R$main * v) / sum(m), cut = sum((R$main * v)[c1]) / sum(m[c1]), mmd = wmed(m), keep1 = sum(m[g < 1]) / sum(m)) })) }))
dc <- dn[, lapply(.SD, function(z) exp(mean(log(z)))), by = .(density, region, city, study)][, lapply(.SD, function(z) exp(mean(log(z)))), by = .(density, city), .SDcols = c("miss", "full", "cut", "mmd", "keep1")]
ref <- dc[density == "const"]; dt <- dc[, .(missing = q3(miss), full_vs_const_pct = 100 * (exp(mean(log(full / ref$full))) - 1), cut_vs_const_pct = 100 * (exp(mean(log(cut / ref$cut))) - 1),
  r_full_with_const = cor(log(full), log(ref$full)), r_cut_with_const = cor(log(cut), log(ref$cut)), sd_change = sd(log(full / ref$full)), r2_cut = cor(log(full), log(cut))^2, r2_share = cor(log(full), log(keep1))^2, r2_mmd = cor(log(full), log(mmd))^2), by = density]
cat("\nDensity scenarios (const = 1.65; A urban China; B urban US; C traffic)\n"); print(dt); fwrite(dt, "wu_boor_density.csv")

# ---- 5. Would more diverse submicron air separate the response from simple diameters? ---
s3 <- rows[table %in% 3:5 & lo1 <= 56 & hi1 >= 600]; on <- g < 0.6
sub <- rbindlist(lapply(s3$id, function(i) { v <- vol_from_n(i)[on]; x <- g[on]; r <- s3[id == i]
  data.table(region = r$region, city = r$city, study = r$study, vmd = wmed(v, x), smd = sum(v) / sum(v / x), main = sum(R$main[on] * v) / sum(v), eq16 = sum(R$eq16[on] * v) / sum(v)) }))
sc <- by_city(sub, c("vmd", "smd", "main", "eq16"))
div <- data.table(distributions = nrow(sub), cities = nrow(sc), sd_ln_main_cities = sd(log(sc$main)), sd_ln_main_all = sd(log(sub$main)),
  r2_main_vmd = r2f(sc, "main", "vmd"), r2_main_vmd_bends = r2f(sc, "main", "vmd", TRUE), r2_main_smd = r2f(sc, "main", "smd"), r2_main_smd_bends = r2f(sc, "main", "smd", TRUE), r2_main_eq16 = cor(log(sc$main), log(sc$eq16))^2)
cat("\nSizes 0.056 to 0.6 um only, Tables S3 to S5\n"); print(div); fwrite(div, "wu_boor_submicron_diversity.csv")

# ---- Check against the figures in the supplement (peak heights per log10 d) --------------
pk <- function(ct, rf, q, a, b) { i <- rows[table == 6 & city == ct & grepl(rf, reference), id]; x <- exp(seq(log(a), log(b), length.out = 400)); round(sapply(i, function(k) max(dens(k, q, x)) * log(10)), 1) }
cat("\nRebuilt peaks: Shanghai Ding M 0.3-1 um", pk("Shanghai", "Ding", "M", .3, 1), "| Shenzhen Lan V", pk("Shenzhen", "Lan", "V", .3, 1), "| Zhengzhou M", pk("Zhengzhou", "Yu", "M", .6, 1.5), "| Bamako V", pk("Bamako", "Val", "V", .06, .3), "\n")

# ---- Figure -----------------------------------------------------------------------------
W[, region := factor(region, c("NAAN", "EU", "EA", "CSSA", "LA", "WA", "AF"), c("N. America, Australia", "Europe", "East Asia", "South and SE Asia", "Latin America", "West Asia", "Africa"))]
lab <- c(main_cut = "Response from sizes\nbelow 0.81 \u00b5m only", keep1 = "Share of volume\nbelow 1 \u00b5m", vmd = "Volume median\ndiameter (\u00b5m)", smd = "Sauter\ndiameter (\u00b5m)")
L <- melt(W[, c("region", "city", "main_full", names(lab)), with = FALSE], id.vars = c("region", "city", "main_full"))
key <- c(main_cut = "Response, cut at 0.81 um", keep1 = "Share above 1 um", vmd = "Volume median diameter", smd = "Sauter diameter")
tt <- t2[curve == "main" & set == "all tables"]; L[, panel := sprintf("%s\nlog-scale R\u00b2 = %.2f", lab[as.character(variable)], tt$R2[match(key[as.character(variable)], tt$measure)])]
L[, panel := factor(panel, unique(panel))]
f <- ggplot(L, aes(value, main_full, colour = region, shape = region)) + geom_point(size = 2) + facet_wrap(~panel, scales = "free_x", nrow = 1) + scale_y_log10() +
  scale_colour_manual(values = c("#0072B2", "#56B4E9", "#D55E00", "#E69F00", "#009E73", "#CC79A7", "#000000"), drop = TRUE) + scale_shape_manual(values = c(16, 17, 15, 18, 8, 3, 4), drop = TRUE) +
  labs(x = NULL, y = "Predicted response per unit volume,\nall sizes up to 2.5 \u00b5m (1/\u00b5m)", colour = NULL, shape = NULL) + theme_bw(10) + theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.background = element_blank())
ggsave("wu_boor_response.png", f, width = 10, height = 4.2, dpi = 200, bg = "white")
cat("\nDONE\n")
