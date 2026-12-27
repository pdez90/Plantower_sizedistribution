# Is the GRIMM diameter conversion right? Test it against the mobility spectrometer (SEMS) at JPL.
# SEMS sizes particles by electrical mobility, so its diameters do not depend on refractive index.
# The conversion is judged only by agreement with SEMS. PurpleAir enters in section 6 alone.
# Run in the Plantower_size folder:  Rscript R_analysis/jpl_sems_grimm_comparison.R
#
# Limits: the SEMS here stops at 0.42 um, so nothing above about 0.4 um is tested. It is a prototype.
# It sampled at outdoor-like humidity, while the EDM 164 inlet is heated above ambient temperature.

invisible(capture.output(suppressMessages(source("R_analysis/jpl_size_range_tests.R"))))
source("R_analysis/grimm_diameters.R")
set.seed(8); B <- 2000; OUT <- "R_analysis/jpl_sems_"
MIN_PULSE <- 300        # mV. Below this the SEMS optics were failing (hot May afternoons, counts near zero)
index <- function(a, b) complex(real = a, imaginary = b)

# ---- 1. SEMS hours, with the instrument's own humidity and status -----------------------

sems_status <- function(file, fmt, rh, flag, pulse = NULL) {
  s <- fread(data_file(file), fill = TRUE)
  setnames(s, names(s)[startsWith(names(s), "Time (PST")][1], "time")
  s <- s[, .(hour = hour_id(to_seconds(time, fmt)), rh = suppressWarnings(as.numeric(get(rh))), flag = as.character(get(flag)),
             pulse = if (is.null(pulse)) NA_real_ else suppressWarnings(as.numeric(get(pulse))))]
  s[!is.na(hour), .(rh = as.numeric(median(rh, na.rm = TRUE)), pulse = as.numeric(median(pulse, na.rm = TRUE)),
                    clean = mean(flag %in% c("00040", "mn"))), by = hour]
}
status <- list(sems_status("ADI SEMS_1-min_2023.csv", "%Y/%m/%d %I:%M:%S %p", "RH (%)", "Flags"),
               sems_status("ADI SEMS_1-min_2022.csv", "%m/%d/%Y %I:%M:%S %p", "RH (%)", "Status flags (char)", "Pulse height (mV)"))
names(status) <- c("Fall 2022", "May 2023")

prepare <- function(S, label) {
  st <- status[[label]]; h <- intersect(S$hour, gr[is.finite(g_pm25), hour]); all_n <- length(h)
  p <- st$pulse[match(h, st$hour)]; good <- is.na(p) | p >= MIN_PULSE; h <- h[good]
  n <- S$n[match(h, S$hour), ]; n[!is.finite(n) | n < 0] <- 0
  dl <- log10(S$d[2] / S$d[1])
  list(label = label, hour = h, day = day_id(h), n = n, d = S$d, edge = log(c(S$d * 10^(-dl / 2), tail(S$d, 1) * 10^(dl / 2))),
       cum = cbind(0, t(apply(n, 1, cumsum))), G = counts[match(h, gr$hour), ], rh = st$rh[match(h, st$hour)],
       clean = st$clean[match(h, st$hour)], all_n = all_n)
}
P <- list(prepare(sems_fall, "Fall 2022"), prepare(sems_spring, "May 2023")); names(P) <- names(status)
TOP <- min(vapply(P, function(p) exp(max(p$edge)), 0)) * 0.999
cat("SEMS upper limit used:", round(TOP, 4), "um\n")
data_tab <- rbindlist(lapply(P, function(p) data.table(period = p$label, first = format(hour_date(min(p$hour)), "%d %b %Y"),
  last = format(hour_date(max(p$hour)), "%d %b %Y"), hours_with_both = p$all_n, hours_dropped_low_pulse = p$all_n - length(p$hour),
  hours_used = length(p$hour), days_used = uniqueN(p$day), hours_with_purpleair = sum(p$hour %in% both$hour),
  median_sems_rh = median(p$rh, na.rm = TRUE))))
cat("\nConcurrent data\n"); print(data_tab); fwrite(data_tab, paste0(OUT, "overlap_data.csv"))

# ---- 2. Counts from each instrument -----------------------------------------------------

e0 <- c(bin_lo, tail(bin_hi, 1))[1:18]                      # thresholds, 0.25 to 3.5 um
below <- function(p, x) { i <- pmin(findInterval(log(x), p$edge), length(p$edge) - 1)     # SEMS count below x
  w <- (log(x) - p$edge[i]) / (p$edge[i + 1] - p$edge[i]); p$cum[, i] * (1 - w) + p$cum[, i + 1] * w }
# GRIMM count above diameter x, when its thresholds sit at e
grimm_above <- function(p, e, x) { w <- pmin(1, pmax(0, (log(e[-1]) - log(x)) / diff(log(e)))); as.vector(p$G[, seq_along(w)] %*% w) }
# ln(SEMS / GRIMM) counts from each of the first four thresholds up to TOP
gap <- function(p, e, scale = 1, keep = TRUE) {
  g <- grimm_above(p, e, TOP); ln <- function(v) log(ifelse(v > 0, v, NA))
  m <- vapply(1:4, function(j) ln(scale * (below(p, TOP) - below(p, e[j]))) - ln(grimm_above(p, e, e[j]) - g), numeric(length(p$hour)))
  m[!is.finite(m)] <- NA; m[!keep, ] <- NA; m
}
by_day <- function(p, m) as.matrix(data.table(m)[, lapply(.SD, function(v) as.numeric(median(v, na.rm = TRUE))), by = .(day = p$day)][, -1])
centre <- function(d) colMeans(d, na.rm = TRUE)
ci <- function(d) apply(replicate(B, centre(d[sample(nrow(d), replace = TRUE), , drop = FALSE])), 1, quantile, c(.025, .975), na.rm = TRUE)

scen <- list(`As reported` = e0, `Mie, 1.45+0.001i` = grimm_convert(e0, index(1.45, .001)), `Mie, 1.48+0.001i` = grimm_convert(e0, index(1.48, .001)),
             `Mie, 1.52+0.002i` = grimm_convert(e0, index(1.52, .002)), `Mie, 1.55+0.01i` = grimm_convert(e0, index(1.55, .01)),
             `10% larger` = e0 * 1.1, `20% larger` = e0 * 1.2)
agree <- rbindlist(lapply(P, function(p) rbindlist(lapply(names(scen), function(s) {
  e <- scen[[s]]; d <- by_day(p, gap(p, e)); q <- ci(d); c0 <- centre(d)
  data.table(period = p$label, scenario = s, threshold = e0[1:4], converted = e[1:4], sems_over_grimm = exp(c0), lo = exp(q[1, ]), hi = exp(q[2, ]),
             typical_factor = exp(sqrt(mean(c0^2))))
}))))
fwrite(agree, paste0(OUT, "agreement.csv"))
cat("\nSEMS / GRIMM counts from each threshold to", round(TOP, 3), "um (1 = agreement)\n")
print(dcast(agree[, .(period, scenario, threshold, v = sprintf("%.2f (%.2f-%.2f)", sems_over_grimm, lo, hi), typical = round(typical_factor, 2))],
            period + scenario + typical ~ threshold, value.var = "v"))
track <- rbindlist(lapply(P, function(p) data.table(period = p$label, threshold = e0[1:4], spearman = vapply(1:4, function(j)
  cor(below(p, TOP) - below(p, scen[[4]][j]), grimm_above(p, scen[[4]], scen[[4]][j]), method = "spearman", use = "complete.obs"), 0))))
closer <- rbindlist(lapply(P, function(p) { a <- by_day(p, gap(p, e0)); rbindlist(lapply(names(scen)[-1], function(s) {
  b <- by_day(p, gap(p, scen[[s]])); tf <- function(m) exp(sqrt(mean(centre(m)^2)))
  z <- replicate(B, { i <- sample(nrow(a), replace = TRUE); tf(b[i, ]) - tf(a[i, ]) })
  data.table(period = p$label, scenario = s, as_reported = tf(a), converted = tf(b), change = tf(b) - tf(a), lo = quantile(z, .025), hi = quantile(z, .975),
             days_closer = mean(sqrt(rowMeans(b^2)) < sqrt(rowMeans(a^2)), na.rm = TRUE)) })) }))
fwrite(closer, paste0(OUT, "conversion_gain.csv")); cat("\nTypical SEMS / GRIMM mismatch factor, before and after conversion\n"); print(closer)
cat("\nHour-to-hour rank correlation of the counts\n"); print(dcast(track, period ~ threshold, value.var = "spearman"))

# ---- 3. The diameter at which SEMS reaches the count GRIMM reports, for each threshold ---

implied <- function(p, e, keep = TRUE, scale = 1) {
  tail_g <- grimm_above(p, e, TOP)
  m <- vapply(1:4, function(j) {
    target <- below(p, TOP) - (rowSums(p$G[, j:17]) - tail_g) / scale     # SEMS count below the implied diameter
    vapply(seq_along(target), function(i) if (!is.finite(target[i]) || target[i] <= 0 || target[i] >= p$cum[i, ncol(p$cum)]) NA_real_ else
      { k <- findInterval(target[i], p$cum[i, ], all.inside = TRUE); d <- p$cum[i, k + 1] - p$cum[i, k]
        p$edge[k] + (if (d > 0) (target[i] - p$cum[i, k]) / d else .5) * (p$edge[k + 1] - p$edge[k]) }, 0)
  }, numeric(length(p$hour)))
  m[!keep, ] <- NA; m
}
implied_tab <- rbindlist(lapply(P, function(p) rbindlist(lapply(c("As reported", "Mie, 1.52+0.002i"), function(s) {
  d <- by_day(p, implied(p, scen[[s]])); q <- ci(d)
  data.table(period = p$label, larger_particles_from = s, reported = e0[1:4], implied = exp(centre(d)), lo = exp(q[1, ]), hi = exp(q[2, ]),
             mie_1.45 = scen[[2]][1:4], mie_1.52 = scen[[4]][1:4], mie_1.55 = scen[[5]][1:4])
}))))
fwrite(implied_tab, paste0(OUT, "implied_diameters.csv"))
cat("\nDiameter implied by SEMS for each GRIMM threshold (um)\n"); print(implied_tab[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])

# ---- 4. Which refractive index agrees best with SEMS? -----------------------------------

# Thresholds 0.25, 0.28 and 0.30 um: with a low index the 0.35 um one would pass the SEMS limit
grid <- CJ(real = seq(1.34, 1.62, .01), imag = c(0, .002, .005, .01, .02))
grid_e <- lapply(seq_len(nrow(grid)), function(i) grimm_convert(e0, index(grid$real[i], grid$imag[i])))
usable <- vapply(grid_e, function(e) all(is.finite(e)) && all(diff(e) > 0) && e[3] < TOP * .93, TRUE); grid <- grid[usable]; grid_e <- grid_e[usable]
misfit <- function(m) sqrt(rowMeans(m^2))                    # rows: grid; columns: thresholds
fit_index <- function(p, scale = 1, keep = TRUE, B = 1000, use = 1:3) {
  days <- lapply(grid_e, function(e) by_day(p, gap(p, e, scale, keep))); nd <- nrow(days[[1]])
  A <- array(unlist(days), c(nd, 4, length(days)))[, use, , drop = FALSE]
  score <- function(i) misfit(t(apply(A[i, , , drop = FALSE], c(2, 3), mean, na.rm = TRUE)))
  s <- score(seq_len(nd)); b <- if (B) replicate(B, grid$real[which.min(score(sample(nd, replace = TRUE)))]) else NA
  k0 <- grid$imag == .002
  list(best = data.table(period = p$label, best_real = grid$real[which.min(s)], best_imag = grid$imag[which.min(s)], misfit_factor = exp(min(s)),
       lo = quantile(b, .025, na.rm = TRUE), hi = quantile(b, .975, na.rm = TRUE), best_real_at_0.002i = grid$real[k0][which.min(s[k0])],
       misfit_1.52 = exp(s[grid$real == 1.52 & k0]), days = sum(rowSums(is.finite(A[, , 1, drop = FALSE])) > 0)), score = s)
}
fits <- list()
add <- function(test, ...) for (p in P) fits[[length(fits) + 1]] <<- cbind(test = test, fit_index(p, ...)$best)
main_fit <- lapply(P, fit_index)
for (m in main_fit) fits[[length(fits) + 1]] <- cbind(test = "All usable hours", m$best)
add("SEMS counts 20% too low", scale = 1.25); add("SEMS counts 10% too low", scale = 1 / .9)
add("SEMS counts 10% too high", scale = 1 / 1.1); add("SEMS counts 20% too high", scale = 1 / 1.2)
add("Without the 0.25 um threshold", use = 2:3)
for (p in P) { q <- quantile(p$rh, c(1/3, 2/3), na.rm = TRUE); hr <- (p$hour - 8) %% 24
  sub <- list(p$rh <= q[1], p$rh > q[1] & p$rh <= q[2], p$rh > q[2], p$clean >= .95, hr >= 10 & hr < 18, hr < 6)
  nm <- c(sprintf("SEMS humidity: %s third", c("lowest", "middle", "highest")), "SEMS status flags clean", "10:00 to 18:00", "0:00 to 6:00")
  for (i in seq_along(sub)) { k <- sub[[i]] %in% TRUE; if (sum(k) >= 50) { f <- fit_index(p, keep = k)$best
    f[, `:=`(median_rh = median(p$rh[k], na.rm = TRUE), hours = sum(k))]; fits[[length(fits) + 1]] <- cbind(test = nm[i], f) } } }
fits <- rbindlist(fits, fill = TRUE); fwrite(fits, paste0(OUT, "best_index.csv"))
cat("\nRefractive index that agrees best with SEMS\n"); print(fits[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
scores <- rbindlist(lapply(P, function(p) data.table(period = p$label, grid, factor = exp(main_fit[[p$label]]$score))))
fwrite(scores, paste0(OUT, "index_scores.csv"))

# ---- 5. Humidity and composition --------------------------------------------------------

E <- scen[["Mie, 1.52+0.002i"]]
hum <- rbindlist(lapply(P, function(p) { g <- gap(p, E); i <- implied(p, E)
  rbindlist(lapply(1:4, function(j) { d <- data.table(r = g[, j], rh = p$rh, day = p$day)[is.finite(r) & is.finite(rh)]
    slope <- function(z) coef(lm(r ~ rh, z))[[2]] * 10; u <- split(d, d$day)
    b <- replicate(500, slope(rbindlist(u[sample(length(u), replace = TRUE)])))
    data.table(period = p$label, threshold = e0[j], spearman = cor(d$r, d$rh, method = "spearman"), pct_per_10_rh = 100 * (exp(slope(d)) - 1),
               lo = 100 * (exp(quantile(b, .025)) - 1), hi = 100 * (exp(quantile(b, .975)) - 1)) })) }))
fwrite(hum, paste0(OUT, "humidity.csv")); cat("\nChange in SEMS / GRIMM per 10 points of SEMS humidity\n"); print(hum)

sp <- fread(data_file("FilterBased_ChemSpecPM25_SPARTAN.csv"), skip = 1, fill = TRUE); setnames(sp, trimws(names(sp)))
sp[, start := hour_id(to_seconds(sprintf("%d-%d-%d %d", as.integer(Start_Year_local), as.integer(Start_Month_local), as.integer(Start_Day_local),
                                         as.integer(Start_hour_local)), "%Y-%m-%d %H"))]
sp[, Value := suppressWarnings(as.numeric(Value))]
want <- c(Sulfate = "Sulfate", Nitrate = "Nitrate", Ammonium = "Ammonium", `Black carbon` = "BC PM2.5", Sulfur = "Sulfur", Mass = "PM2.5 mass")
chem <- Reduce(function(a, b) merge(a, b, by = "start", all = TRUE), lapply(names(want), function(w) {
  d <- sp[grepl(want[[w]], Parameter_Name, ignore.case = TRUE, useBytes = TRUE) & !grepl("reconstruct", Parameter_Name, ignore.case = TRUE, useBytes = TRUE)]
  setnames(d[, .(v = mean(Value, na.rm = TRUE)), by = start], "v", w) }))
chem[, Sulfur := Sulfur / 1000]                              # reported in ng/m3
comp <- rbindlist(lapply(P, function(p) { g <- gap(p, E)
  chem[, { k <- p$hour >= start & p$hour < start + 24
    if (sum(k) >= MIN_HOURS_DAY) data.table(period = p$label, r = median(g[k, 3], na.rm = TRUE), r1 = median(g[k, 1], na.rm = TRUE), rh = mean(p$rh[k])) else NULL },
    by = c("start", names(want))] }), fill = TRUE)
if ("period" %in% names(comp)) comp <- comp[!is.na(period)]
fwrite(comp, paste0(OUT, "composition_days.csv"))
cat("\nFilter days with SEMS and GRIMM:", nrow(comp), "\n")
comp_tab <- rbindlist(lapply(setdiff(names(want), "Mass"), function(w) { x <- comp[[w]] / comp$Mass; k <- is.finite(x) & is.finite(comp$r)
  if (sum(k) < 8) return(data.table(component = w, days = sum(k)))
  t3 <- suppressWarnings(cor.test(x[k], comp$r[k], method = "spearman")); t1 <- suppressWarnings(cor.test(x[k], comp$r1[k], method = "spearman"))
  data.table(component = w, days = sum(k), median_share = median(x[k]), rho_0.30 = t3$estimate, p_0.30 = t3$p.value, rho_0.25 = t1$estimate, p_0.25 = t1$p.value) }), fill = TRUE)
fwrite(comp_tab, paste0(OUT, "composition.csv")); cat("Share of mass against SEMS / GRIMM\n"); print(comp_tab)

# ---- 6. Merged sizes: SEMS from 0.1 um up to the join, converted GRIMM above it ----------

signal <- function(d) volume(d) * curves$v2_fig5(d)
merged <- function(p, e, join = e[1], from = .1, top = 2.5) {       # join must be a GRIMM threshold
  k <- p$d >= from & p$d < join; j <- which(e[-length(e)] >= join - 1e-9)
  add <- function(f, t) { w <- vapply(j, function(i) over_bin(e[i], e[i + 1], function(d) if (d < t) f(d) else 0, k = 24), 0)
    as.vector(p$G[, j] %*% w) + if (from < join) as.vector(p$n[, k, drop = FALSE] %*% vapply(p$d[k], f, 0)) else 0 }
  v <- add(volume, top); v1 <- add(volume, 1); vc <- add(volume, .81)
  data.table(full = add(signal, top) / v, cut = add(signal, .81) / vc, share1 = 1 - v1 / v)
}
builds <- list(`GRIMM only, as reported` = function(p) merged(p, e0, from = 1), `GRIMM only, converted` = function(p) merged(p, E, from = 1),
               `SEMS 0.1 to 0.26 + converted GRIMM` = function(p) merged(p, E), `SEMS 0.1 to 0.37 + converted GRIMM` = function(p) merged(p, E, E[4]),
               `SEMS 0.1 to 0.25 + GRIMM as reported` = function(p) merged(p, e0))
M <- lapply(builds, function(f) rbindlist(lapply(P, function(p) cbind(hour = p$hour, f(p)))))
bias <- list()
for (b in names(M)) {
  h <- merge(both[g_pm25 >= MIN_GRIMM_PM, .(hour, pa, ref = g_pm25)], M[[b]], by = "hour")
  d <- h[, c(.(hours = .N), lapply(.SD, mean)), by = .(day = day_id(hour)), .SDcols = c("pa", "ref", "full", "cut", "share1")][hours >= MIN_HOURS_DAY]
  f <- filters[, { x <- M[[b]][hour >= start & hour < start + 24]; if (nrow(x) >= MIN_HOURS_DAY) x[, lapply(.SD, mean), .SDcols = c("full", "cut", "share1")] else NULL }, by = .(start, pa, ref)]
  for (s in c("Hourly, GRIMM", "Daily, GRIMM", "Daily, filters")) {
    z <- copy(switch(s, `Hourly, GRIMM` = h, `Daily, GRIMM` = d, f)); z[, `:=`(ratio = pa / ref, diff = pa - ref)]
    z[, week := if (s == "Daily, GRIMM") floor((day + 3) / 7) else week_id(if (s == "Daily, filters") start else hour)]
    for (y in c("ratio", "diff")) for (x in c("full", "cut", "share1")) bias[[length(bias) + 1]] <- cbind(data.table(sizes = b, data = s, bias = y, measure = x), r2_ci(z, y, x, B = 500))
  }
}
bias <- rbindlist(bias); fwrite(bias, paste0(OUT, "merged_bias.csv"))
cat("\nR2 of PurpleAir bias on the days with SEMS\n")
print(dcast(bias[, .(sizes, data, bias, measure, n, v = sprintf("%.2f (%.2f-%.2f)%s", R2, lo, hi, ifelse(slope_sign < 0, " neg", "")))], data + n + bias + sizes ~ measure, value.var = "v"))

# Does adding SEMS change how much the predicted response explains? Same hours or days, paired; also by period
paired <- list()
for (per in c("Both periods", "Fall 2022"))   # May 2023 alone has only four weeks to resample
  for (s in c("Hourly, GRIMM", "Daily, GRIMM", "Daily, filters")) {
  w <- both[g_pm25 >= MIN_GRIMM_PM & hour %in% unlist(lapply(if (per == "Both periods") P else P[per], `[[`, "hour")), .(hour, pa, ref = g_pm25)]
  for (i in seq_along(M)) w <- merge(w, setnames(M[[i]][, .(hour, full)], "full", paste0("b", i)), by = "hour")
  nb <- paste0("b", seq_along(M))
  z <- if (s == "Hourly, GRIMM") w[, week := week_id(hour)] else if (s == "Daily, GRIMM")
    w[, c(.(hours = .N), lapply(.SD, mean)), by = .(day = day_id(hour)), .SDcols = c("pa", "ref", nb)][hours >= MIN_HOURS_DAY][, week := floor((day + 3) / 7)] else
    filters[, { x <- w[hour >= start & hour < start + 24]; if (nrow(x) >= MIN_HOURS_DAY) x[, lapply(.SD, mean), .SDcols = nb] else NULL }, by = .(start, pa, ref)][, week := week_id(start)]
  if (nrow(z) < 10) next
  z[, `:=`(ratio = pa / ref, diff = pa - ref)]
  for (y in c("ratio", "diff")) for (i in 3:4) { k <- tryCatch(compare(z, y, "b2", nb[i]), error = function(e) data.table(change = r2(z, y, nb[i]) - r2(z, y, "b2"), lo = NA_real_, hi = NA_real_))
    paired[[length(paired) + 1]] <- data.table(period = per, data = s, bias = y, n = nrow(z), merged = names(M)[i], grimm_only = r2(z, y, "b2"), merged_R2 = r2(z, y, nb[i]),
      change = k$change, lo = k$lo, hi = k$hi) }
}
paired <- rbindlist(paired); fwrite(paired, paste0(OUT, "merged_change.csv"))
cat("\nChange in R2 from adding SEMS (converted GRIMM alone, then merged)\n"); print(paired)

# ---- 7. Figure --------------------------------------------------------------------------

mu <- "\u00b5m"; cols <- c(SEMS = "black", `GRIMM as reported` = "#D55E00", `GRIMM converted` = "#0072B2")
spec <- rbindlist(lapply(P, function(p) { dl <- log10(p$d[2] / p$d[1]); g <- apply(p$G[, 1:10], 2, median) / 1000
  step <- function(e, s) data.table(period = p$label, series = s, x = rep(e[1:11], each = 2)[2:21], y = rep(g / diff(log10(e[1:11])), each = 2))
  rbind(data.table(period = p$label, series = "SEMS", x = p$d, y = apply(p$n, 2, median) / dl / 1000)[x > .2], step(e0, "GRIMM as reported"), step(E, "GRIMM converted")) }))
pa1 <- ggplot(spec, aes(x, y, colour = series, linetype = series)) + geom_line(linewidth = .6) + facet_wrap(~period) + scale_x_log10(breaks = c(.2, .3, .4, .6, .8)) +
  scale_y_log10(labels = function(v) format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)) + scale_colour_manual(values = cols, name = NULL, breaks = names(cols)) +
  scale_linetype_manual(values = c(SEMS = 1, `GRIMM as reported` = 2, `GRIMM converted` = 1), name = NULL, breaks = names(cols)) +
  labs(x = paste0("Diameter (", mu, ")"), y = expression("Median count, dN/dlogD (cm"^-3*")"), tag = "a")
lines <- rbindlist(lapply(c("As reported", "Mie, 1.45+0.001i", "Mie, 1.52+0.002i", "Mie, 1.55+0.01i"), function(s) data.table(s = sub("Mie, ", "", s), x = e0[1:4], y = scen[[s]][1:4])))
pt <- implied_tab[larger_particles_from == "Mie, 1.52+0.002i"]
pb1 <- ggplot(lines, aes(x, y)) + geom_line(aes(linetype = s), colour = "grey40", linewidth = .5) +
  geom_pointrange(data = pt, aes(reported, implied, ymin = lo, ymax = hi, colour = period, shape = period), size = .4, position = position_dodge(.006)) +
  scale_colour_manual(values = c("#0072B2", "#D55E00"), name = NULL) + scale_shape_discrete(name = NULL) +
  scale_linetype_manual(values = c("As reported" = 1, "1.45+0.001i" = 2, "1.52+0.002i" = 4, "1.55+0.01i" = 3), name = NULL, guide = guide_legend(nrow = 2)) +
  labs(x = paste0("GRIMM threshold as reported (", mu, ")"), y = paste0("Diameter implied by SEMS (", mu, ")"), tag = "b")
th <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(size = 9), legend.position = "bottom", legend.box = "vertical",
  legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0), plot.tag = element_text(face = "bold"))
ggsave(paste0(OUT, "grimm_comparison.png"), (pa1 + th) + (pb1 + th) + plot_layout(widths = c(1.7, 1)), width = 7.2, height = 3.8, dpi = 400, bg = "white")
cat("\nWrote CSV files and jpl_sems_grimm_comparison.png to R_analysis\n")
