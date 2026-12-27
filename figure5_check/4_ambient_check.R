# 4_ambient_check.R: does a closer copy of the published response change the ambient results? Rules: plan_ambient_check.md, written first.
# Run: Rscript 4_ambient_check.R <reproducible_R folder>     Reads that folder, writes only to output/ here.
suppressPackageStartupMessages({library(data.table); library(parallel)}); options(width = 200); RNGkind("L'Ecuyer-CMRG")
HERE <- getwd(); ROOT <- normalizePath(commandArgs(TRUE)[1]); source(file.path(ROOT, "config.R")); JPL <- normalizePath(file.path(ROOT, RAW$jpl)); NB <- 2000; NC <- max(1, detectCores() - 2)
OUTF <- function(f) file.path(HERE, "output", f)
p <- fread(OUTF("fitted_response.csv")); source(file.path(HERE, "pms5003_response.R"))
T_fit <- function(D) { a <- (p$floor + (1 - p$floor)*exp(-p$decay*pmax(D - .3, 0)))/(1 + (D/p$D50)^(-p$k)); ifelse(D > 2.2, eff_table1(D), a) }
FAC <- list(primary = function(D) eff_table1(D)*det_fig5(D), closer = T_fit, eq16 = eff_eq16); K <- names(FAC)
vol1 <- function(D) pi/6*D^3; sca <- function(D) vapply(D, function(d) mie(d, complex(real = 1.52, imaginary = .002), 0)$q*pi/4*d^2, 0)
q95 <- function(x) quantile(x, c(.025, .975), names = FALSE, na.rm = TRUE)
score <- function(d, seed, site) { set.seed(seed); w <- split(seq_len(nrow(d)), d$week); X <- as.matrix(d[, ..K]); f <- function(i) as.vector(cor(d$ratio[i], X[i, ]))^2
  e <- f(seq_len(nrow(d))); b <- do.call(rbind, mclapply(1:NB, function(z) f(unlist(w[sample.int(length(w), replace = TRUE)], use.names = FALSE)), mc.cores = NC))
  rbindlist(lapply(2:3, function(j) { r <- log(X[, j]/X[, 1]); ci <- q95(b[, j] - b[, 1]); data.table(site, days = nrow(d), response = K[j], R2_primary = e[1], R2 = e[j], change = e[j] - e[1], lo = ci[1], hi = ci[2],
    cor_lnR = cor(log(X[, j]), log(X[, 1])), mean_shift_pct = 100*(exp(mean(r)) - 1), sd_shift_pct = 100*sd(r)) })) }
## ASCENT, raw association
B <- readRDS(file.path(ROOT, "ascent_purpleair/mechanism/primary_v3/output/hourly_bins.rds")); um <- B$um; h <- as.data.table(B$h); V <- sweep(B$N, 2, vol1(um), `*`)
key <- paste(h$site, h$day); nh <- table(key); keep <- key %in% names(nh)[nh >= 18]; k <- key[keep]; u <- unique(k); s1 <- sca(um)/vol1(um)
R <- V[keep, ] %*% sapply(FAC, function(f) s1*f(um)) / rowSums(V[keep, ]); RD <- rowsum(R, k, reorder = FALSE)/as.vector(nh[u])
D <- h[keep, .(pa = mean(pa), ref = mean(ref)), by = .(site, day, week)][, ratio := pa/ref]; stopifnot(identical(paste(D$site, D$day), rownames(RD))); D <- cbind(D, RD)
A <- rbindlist(lapply(c("Rubidoux","LookRock","SouthDeKalb","LaCasa"), function(s) score(D[site == s], 32, s)))
o4 <- fread(file.path(ROOT, "ascent_purpleair/mechanism/primary_v3/output/04_versions_r2.csv")); chk <- max(abs(A[response == "closer", R2_primary] - o4[measure == "V3"][match(c("Rubidoux","LookRock","SouthDeKalb","LaCasa"), site), R2])); cat("ASCENT, largest difference from the saved primary R2:", signif(chk, 2), "\n"); stopifnot(chk < 1e-3)
## JPL, filter days, GRIMM diameters converted as in the paper
e <- new.env(); e$data_dir <- JPL; suppressMessages(sys.source(file.path(ROOT, "R_analysis/jpl_shared.R"), e))
source(file.path(ROOT, "R_analysis/grimm_diameters.R")); kb <- e$bin_lo < 3.4; e0 <- c(e$bin_lo[kb], tail(e$bin_hi[kb], 1)); ed <- grimm_convert(e0, complex(real = 1.52, imaginary = .002)); C0 <- e$counts[, kb]; J <- list()
for (top in c(2.5, .81)) { w <- function(f) vapply(seq_len(length(ed) - 1), function(i) e$over_bin(ed[i], ed[i + 1], function(d) if (d < top) f(d) else 0, k = 24), 0)
  g <- data.table(hour = e$gr$hour, sapply(FAC, function(f) as.vector(C0 %*% w(function(d) sca(d)*f(d))))/as.vector(C0 %*% w(vol1)))[!is.na(e$gr$g_pm25)]
  m <- rbindlist(lapply(e$filters$start, function(s) g[hour >= s & hour < s + 24, lapply(.SD, mean), .SDcols = K])); J[[as.character(top)]] <- score(cbind(e$filters[, .(ratio, week)], m), 31, paste0("JPL filters, <", top, " um")) }
raw <- rbind(A, rbindlist(J)); sv <- fread(file.path(ROOT, "R_analysis/jpl_diameter_scenarios.csv"))[scenario == "Mie, 1.52+0.002i" & top == "2.5 physical" & data == "Filters, daily" & bias == "ratio"]
chk <- max(abs(unique(raw[site %like% "JPL", .(site, R2_primary)])$R2_primary - c(sv$main_full, sv$main_cut))); cat("JPL, largest difference from the saved primary R2:", signif(chk, 2), "\n"); stopifnot(chk < 2e-3)
cat("\n1. R2 of the daily PurpleAir/reference ratio on modeled response\n"); print(raw[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)]); fwrite(raw, OUTF("ambient_r2.csv"))
## ASCENT, after reference PM2.5 and meteorology (months excluded), same days and code as the paper's optical-model section
setwd(file.path(ROOT, "ascent_optics_composition")); source("scripts/config.R"); source("scripts/test_functions.R"); X <- readRDS(L("hours.rds")); z <- X$z; N <- X$N; ok <- !is.na(z$bc) & !is.na(z$ebc660) & !is.na(z$org); z <- z[ok]; N <- N[ok, ]
Rh <- N %*% sapply(FAC, function(f) sca(X$um)*f(X$um))/as.vector(N %*% vol1(X$um)); Q <- cbind(z[, .(site, day)], Rh)[, lapply(.SD, mean), by = .(site, day)]; old <- readRDS(L("daily_R.rds"))$R
cat("\nLargest relative difference from the saved daily response:", signif(max(abs(merge(Q, old[, .(site, day, a = `A|P`)], by = c("site","day"))[, primary/a - 1])), 2), "\n")
D3 <- merge(X$D, Q, by = c("site","day")); D3[, ratio := pa/ref]; D3 <- D3[site %in% S3][order(factor(site, S3), day)]; E <- metrics(D3, K); bs <- mclapply(draws(D3, 1000, 201), function(i) metrics(D3[i], K), mc.cores = NC)
cat("Days:", nrow(D3), "\n"); setwd(HERE); adj <- rbindlist(lapply(c("R2_months","MAE_months"), function(q) rbindlist(lapply(list(c("primary","baseline"), c("closer","baseline"), c("closer","primary"), c("eq16","primary")), function(m) { d <- E[q, , m[1]] - E[q, , m[2]]; b <- sapply(bs, function(x) x[q, , m[1]] - x[q, , m[2]]); ci <- apply(b, 1, q95)
  data.table(quantity = q, comparison = paste(m, collapse = " - "), site = names(d), estimate = d, lo = ci[1, ], hi = ci[2, ]) }))))
cat("\n2. Change in R2 (measurement bias) and MAE (calibration) in excluded months\n"); print(dcast(adj[, t := sprintf("%.3f (%.3f, %.3f)", estimate, lo, hi)], quantity + comparison ~ factor(site, c(S3, "Mean")), value.var = "t")); fwrite(adj[, !"t"], OUTF("ambient_adjusted.csv")); cat("DONE\n")
