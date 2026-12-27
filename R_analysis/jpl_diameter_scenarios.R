# Do the JPL results depend on what GRIMM "diameter" means? GRIMM bin edges are converted to physical
# diameters with Mie theory for several refractive indices, or simply shifted, and the main tests repeated.
# Run in the Plantower_size folder:  Rscript R_analysis/jpl_diameter_scenarios.R

invisible(capture.output(suppressMessages(source("R_analysis/jpl_size_range_tests.R"))))
source("R_analysis/grimm_diameters.R")
set.seed(6)
index <- function(a, b) complex(real = a, imaginary = b)

# ---- Bin edges under each scenario ------------------------------------------------------

keep_bin <- bin_lo < 3.4                                 # enough to reach 2.5 um after any shift
lo0 <- bin_lo[keep_bin]; hi0 <- bin_hi[keep_bin]; C0 <- counts[, keep_bin]
edges0 <- c(lo0, tail(hi0, 1)); stopifnot(all(abs(hi0[-length(hi0)] - lo0[-1]) < 1e-6))
scen <- list(`As reported` = edges0,
             `Mie, 1.52+0.002i` = grimm_convert(edges0, index(1.52, .002)),
             `Mie, 1.52+0.002i, old angle weights` = grimm_convert(edges0, index(1.52, .002), geometry = "cone"),
             `Mie, 1.45+0.001i` = grimm_convert(edges0, index(1.45, .001)),
             `Mie, 1.55+0.01i` = grimm_convert(edges0, index(1.55, .01)),
             `Mie, 1.52+0.002i, 683 nm` = grimm_convert(edges0, index(1.52, .002), lambda = .683),
             `10% smaller` = edges0 * .9, `10% larger` = edges0 * 1.1, `20% larger` = edges0 * 1.2)
cat("\nBin edges (um) under each scenario\n"); print(round(do.call(cbind, scen), 3))
stopifnot(all(vapply(scen, function(e) all(diff(e) > 0), TRUE)))

# 2.5 um aerodynamic diameter as a physical diameter, 1.65 g/cm3 spheres, with slip correction
slip <- function(d) 1 + (0.066 / d) * (2.34 + 1.05 * exp(-0.39 * d / 0.066))
d_aero <- uniroot(function(d) d^2 * 1.65 * slip(d) - 2.5^2 * slip(2.5), c(1, 2.5))$root
cat("2.5 um aerodynamic is", round(d_aero, 3), "um physical at 1.65 g/cm3\n")

# ---- Size measures ----------------------------------------------------------------------

weights_for <- function(e, f, top) vapply(seq_len(length(e) - 1), function(i)
  over_bin(e[i], e[i + 1], function(d) if (d < top) f(d) else 0, k = 24), 0)
main_signal <- function(d) volume(d) * curves$v2_fig5(d)
eq16_signal <- function(d) volume(d) * curves$v1_eq16(d)
measures <- function(e, top) {
  s <- function(f, t) as.vector(C0 %*% weights_for(e, f, t))
  v <- s(volume, top); v1 <- s(volume, 1); v81 <- s(volume, 0.81)
  data.table(hour = gr$hour, main_full = s(main_signal, top) / v, main_cut = s(main_signal, 0.81) / v81,
             eq16_full = s(eq16_signal, top) / v, eq16_cut = s(eq16_signal, 0.81) / v81,
             share1 = 1 - v1 / v, share81 = 1 - v81 / v)
}
attach_to <- function(g) {
  nm <- setdiff(names(g), "hour"); g <- g[hour %in% gr[!is.na(g_pm25), hour]]
  f <- rbindlist(lapply(filters$start, function(s) g[hour >= s & hour < s + 24, lapply(.SD, mean), .SDcols = nm]))
  d <- merge(both[, .(hour)], g, by = "hour")[, lapply(.SD, mean), by = .(day = day_id(hour)), .SDcols = nm]
  list(`Filters, daily` = cbind(filt2, f), `GRIMM, daily` = merge(daily2, d, by = "day"))
}

res <- list(); shares <- list()
for (sc in names(scen)) for (top in c(2.5, d_aero)) {
  S <- attach_to(measures(scen[[sc]], top)); lab <- if (top == 2.5) "2.5 physical" else "2.5 aerodynamic"
  for (s in names(S)) {
    d <- S[[s]]
    shares[[length(shares) + 1]] <- data.table(scenario = sc, top = lab, data = s,
      median_share_above_0.81 = median(d$share81), median_share_above_1 = median(d$share1),
      median_main_full = median(d$main_full), median_main_cut = median(d$main_cut))
    for (y in c("ratio", "diff")) {
      one <- function(x) r2_ci(d, y, x, B = N)
      drop <- compare(d, y, "main_full", "main_cut"); vs <- compare(d, y, "share1", "main_full")
      a <- one("main_full"); b <- one("main_cut"); h <- one("share1")
      res[[length(res) + 1]] <- data.table(scenario = sc, top = lab, data = s, bias = y, n = a$n,
        main_full = a$R2, main_cut = b$R2, change = drop$change, change_lo = drop$lo, change_hi = drop$hi,
        share_above_1 = h$R2, main_minus_share = vs$change, vs_lo = vs$lo, vs_hi = vs$hi,
        eq16_full = one("eq16_full")$R2, eq16_cut = one("eq16_cut")$R2, sign_full = a$slope_sign, sign_cut = b$slope_sign)
    }
  }
}
res <- rbindlist(res); shares <- rbindlist(shares)
fwrite(res, "R_analysis/jpl_diameter_scenarios.csv"); fwrite(shares, "R_analysis/jpl_diameter_scenario_sizes.csv")
fwrite(data.table(do.call(cbind, scen)), "R_analysis/jpl_diameter_edges.csv")
cat("\nSizes under each scenario\n"); show(shares)
cat("\nR2 of bias, by scenario\n"); show(res)
cat("\nWrote 3 CSV files to R_analysis\n")
