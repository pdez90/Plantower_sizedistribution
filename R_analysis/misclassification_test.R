# misclassification_test.R
# Does the association with PurpleAir bias change if particles assigned to the wrong size are kept (Table 2 of Ouimette et al., 2024)?
# Definitions and reading rules: misclassification_plan.md, written before this was run.
# Run: Rscript misclassification_test.R <folder of the R pipeline> <JPL data folder> <output folder>
suppressPackageStartupMessages({library(data.table); library(parallel)}); options(width = 200)
a <- commandArgs(TRUE); ROOT <- a[1]; JPL <- a[2]; OUT <- a[3]; N <- 2000; NC <- max(1, detectCores() - 1); RNGkind("L'Ecuyer-CMRG")

## Functions of diameter (um) ---------------------------------------------------------------
source(file.path(ROOT, "R_analysis/pms5003_response.R"))
amb <- pms_model()                                                  # refractive index 1.52 + 0.002i
scat <- function(D) vapply(D, function(d) 1.5 * mie(d, complex(real = 1.52, imaginary = 0.002), 0)$q / d, 0)   # exact at every size; amb$scattering is tabulated from 0.15 um only
T2_D <- c(.2, .3, .5, .7, 1, 2, 10)                                 # Table 2: true diameter, then share assigned to each PMS5003 bin
T2 <- rbind(c(0,0,0,0,0), c(1,0,0,0,0), c(1,0,0,0,0), c(.83,.17,0,0,0), c(.55,.45,0,0,0), c(.61,.32,.06,0,0), c(.32,.47,.12,.07,.02))
T2 <- T2 / pmax(rowSums(T2), 1e-12)
BIN_D <- sqrt(c(.3, .5, 1, 2.5, 5) * c(.5, 1, 2.5, 5, 10)); USE <- 1:3   # geometric means; bins up to 2.5 um
assigned <- function(D) vapply(USE, function(j) approx(log(T2_D), T2[, j], log(D), rule = 2)$y, numeric(length(D)))
counted  <- function(D) exp(approx(log(c(.4, 10)), log(c(.0003, .024)), log(D), rule = 1:2)$y) |> (\(v) ifelse(D < .4, .0003, v))()
vol1 <- function(D) pi / 6 * D^3; csca <- function(D) scat(D) * vol1(D)
wsum <- function(D, v) as.vector(matrix(assigned(D), ncol = length(USE)) %*% v)
RESP <- list(`Default optical model` = function(d) scat(d) * eff_table1(d) * det_fig5(d),
             `Equation 16-based`   = function(d) scat(d) * eff_eq16(d),
             `M1 assigned volume`  = function(d) wsum(d, vol1(BIN_D[USE])) / vol1(d),
             `M2 M1 x counted`     = function(d) wsum(d, vol1(BIN_D[USE])) / vol1(d) * counted(d) / .0003,
             `M3 assigned scattering` = function(d) wsum(d, csca(BIN_D[USE])) / vol1(d),
             `M4 rebuilt model`    = function(d) amb$apparent_mass(d) * det_fig5(d))
q <- c(.2, .25, .3, .4, .5, .7, 1, 1.5, 2, 2.5); cat("Response per unit volume, relative to 0.40 um\n"); cv <- data.table(D = q, sapply(RESP, function(f) f(q) / f(.4))); print(round(cv, 2)); fwrite(cv, file.path(OUT, "misclassification_curves.csv"))
VN <- names(RESP); q95 <- function(x) quantile(x, c(.025, .975), names = FALSE)

## Paired week bootstrap: R2 of the ratio on each response, and difference from the first
score <- function(d, seed) { set.seed(seed); w <- split(seq_len(nrow(d)), d$week); X <- as.matrix(d[, ..VN]); y <- d$ratio
  f <- function(i) as.vector(cor(y[i], X[i, ]))^2; e <- f(seq_len(nrow(d))); ix <- lapply(1:N, function(b) unlist(w[sample.int(length(w), replace = TRUE)], use.names = FALSE)); b <- do.call(rbind, mclapply(ix, f, mc.cores = NC))
  k <- y > 0; el <- vapply(VN, function(v) unname(coef(lm(log(y[k]) ~ log(X[k, v])))[2]), 0)
  rbindlist(lapply(seq_along(VN), function(v) { ci <- q95(b[, v]); dc <- q95(b[, v] - b[, 1]); data.table(version = VN[v], days = nrow(d), R2 = e[v], lo = ci[1], hi = ci[2], sign = sign(cor(y, X[, v])), diff = e[v] - e[1], diff_lo = dc[1], diff_hi = dc[2], pct_per_pct = el[v]) })) }

## JPL ---------------------------------------------------------------------------------------
data_dir <- JPL; suppressMessages(source(file.path(ROOT, "R_analysis/jpl_shared.R")))
cut_w <- function(f, hi) per_bin(function(d) if (d < hi) f(d) else 0); J <- list()
for (u in c("0.25-2.5 um", "0.25-0.81 um")) { hi <- if (u == "0.25-2.5 um") Inf else .81; den <- as.vector(cf %*% cut_w(vol1, hi)); g <- data.table(hour = gr$hour, sapply(RESP, function(f) as.vector(cf %*% cut_w(function(d) vol1(d) * f(d), hi)) / den))[!is.na(gr$g_pm25)]
  m <- rbindlist(lapply(filters$start, function(s) g[hour >= s & hour < s + 24, lapply(.SD, mean), .SDcols = VN])); J[[u]] <- cbind(site = "JPL, filters", range = u, score(cbind(filters[, .(ratio, week)], m), 31)) }
J <- rbindlist(J); old <- fread(file.path(ROOT, "R_analysis/jpl_response_definitions.csv"))[data == "Filters, daily"]
chk <- c(J[version == VN[1], R2] - old[version == "v2_fig5", R2_ratio], J[version == VN[2], R2] - old[version == "v1_eq16", R2_ratio], J[version == VN[6], R2] - old[version == "v3_redistributed", R2_ratio]); cat("\nJPL, largest difference from saved R2:", max(abs(chk)), "\n"); stopifnot(max(abs(chk)) < 1e-3)

## ASCENT ------------------------------------------------------------------------------------
V3 <- file.path(ROOT, "ascent_purpleair/mechanism/primary_v3/output"); B <- readRDS(file.path(V3, "hourly_bins.rds")); um <- B$um; h <- as.data.table(B$h); V <- sweep(B$N, 2, vol1(um), `*`)
key <- paste(h$site, h$day); nh <- table(key); keep <- key %in% names(nh)[nh >= 18]; R <- V[keep, ] %*% sapply(RESP, function(f) f(um)) / rowSums(V[keep, ]); k <- key[keep]; u <- unique(k); RD <- rowsum(R, k, reorder = FALSE) / as.vector(nh[u])
D <- h[keep, .(pa = mean(pa), ref = mean(ref)), by = .(site, day, week)][, ratio := pa / ref]; stopifnot(identical(paste(D$site, D$day), rownames(RD))); D <- cbind(D, RD)
A <- rbindlist(lapply(c("Rubidoux", "LookRock", "SouthDeKalb", "LaCasa"), function(s) cbind(site = s, range = "0.013-0.81 um", score(D[site == s], 32)))); o4 <- fread(file.path(V3, "04_versions_r2.csv"))
chk <- c(A[version == VN[1], R2] - o4[measure == "V3"][match(unique(A$site), site), R2], A[version == VN[2], R2] - o4[measure == "V1"][match(unique(A$site), site), R2]); cat("ASCENT, largest difference from saved R2:", max(abs(chk)), "\n"); stopifnot(max(abs(chk)) < 1e-3)
res <- rbind(J, A); fwrite(res, file.path(OUT, "misclassification_results.csv")); print(res[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)], nrows = 100)

## Detection limit for 1.52 + 0.002i ------------------------------------------------------------
psl <- pms_model(complex(real = 1.59, imaginary = 0)); bei <- pms_model(complex(real = 1.48, imaginary = .011)); inv <- function(m, p) uniroot(function(d) log(m$peak_power(d) / p), c(.16, .40), tol = 1e-6)$root
cat("\nPower at the focal point (W), rebuilt | published:\n"); print(data.table(D = c(.3, .4, .7, 1, 2, 10), rebuilt = signif(amb$peak_power(c(.3, .4, .7, 1, 2, 10)), 3), published = c(3.13e-8, 7.46e-8, 1.37e-7, 3.89e-7, 8.73e-7, 1.11e-5)))
dl <- data.table(quantity = c("Limit for 1.48+0.011i when polystyrene (1.59) is detected at 0.26 um; published 0.30", "Limit for 1.52+0.002i when polystyrene is detected at 0.26 um", "Limit for polystyrene when 1.52+0.002i is detected at 0.30 um"), um = c(inv(bei, psl$peak_power(.26)), inv(amb, psl$peak_power(.26)), inv(psl, amb$peak_power(.30)))); print(dl); fwrite(dl, file.path(OUT, "detection_limit.csv")); cat("DONE\n")
