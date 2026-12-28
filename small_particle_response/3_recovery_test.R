# Step 3. Simulated sensors with a known midpoint, estimated with the method of step 2. Follows plan.md.
# Rscript 3_recovery_test.R <sites.rds> <results folder>
# The upper and lower bounds in the simulations keep the predictions of the excluded months fixed: fitting again in every resample of every simulated sensor would take days.
a0 <- commandArgs(FALSE); HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", a0, value = TRUE)))); source(file.path(HERE, "functions.R"))
a <- commandArgs(TRUE); S <- readRDS(a[1])$S; OUT <- a[2]; DD <- readRDS(file.path(dirname(a[1]), "days.rds"))$DD; NR <- 500; NBAND <- 200; NB <- 401; options(width = 220, datatable.print.nrows = 400)
TRUTH <- c(`0.15` = "0.150", `0.20` = "0.200", `0.25` = "0.250", `0.30` = "0.300", none = "B")
one <- function(n) { s <- S[[n]]; d <- DD[[n]]; y <- log(d$pa); k <- s$kappa; g0 <- list(k = k, dT = 4.8); q <- function(grow, scale = 1) daily(s, d, hourly(s, 1, .01, grow, scale)); Zb <- base(d)
  # diameters inside the sensor = reported x scale x growth
  Tq <- list(`noise only` = q(g0), `sizes 10% low` = q(g0, 1.1), `sizes 10% high` = q(g0, .9), `growth too small` = q(list(k = 1.5*k, dT = 3.2)), `growth too large` = q(NULL), `sizes 10% low, growth too small` = q(list(k = 1.5*k, dT = 3.2), 1.1), `sizes 10% low, growth ignored` = q(g0, 1.1)); Tq$`growth ignored` <- Tq$`noise only`
  FX <- c(1, 1.05, 1.11, 1.18, 1.25); for (f in FX) Tq[[sprintf("fixed growth %.2f, ignored", f)]] <- q(if (f == 1) NULL else list(fixed = f))
  ci <- c(3:length(CN), 2); fit <- list(growth = q(g0)[, ci], none = q(NULL)[, ci]); as_none <- c("growth ignored", "sizes 10% low, growth ignored", grep("^fixed", names(Tq), value = TRUE))
  wk <- as.integer(factor(d$wk)); nw <- max(wk); ms <- split(seq_along(y), d$mon); W <- wkw(d$wk, NB, 9); nW <- as.vector(W %*% tabulate(wk)); out <- RL <- list(); NG <- length(GRID)
  obs <- sapply(fit, function(Q) GRID[which.min(rms(lomo(Zb, Q, y, d$mon))[seq_along(GRID)])])
  for (cs in names(Tq)) for (tr in names(TRUTH)) { if (grepl("^fixed", cs) && tr != "0.25") next
    x <- cbind(1, Tq[[cs]][, TRUTH[tr]], Zb); b <- qr.coef(qr(x), y); mu <- as.vector(x %*% b); e <- y-mu; e <- e*sqrt(length(y)/(length(y)-5)); set.seed(100+match(n, names(S)))
    Y <- mu+e*matrix(sample(c(-1, 1), nw*NR, TRUE), nw)[wk, ]; Q <- fit[[if (cs %in% as_none) "none" else "growth"]]; SW <- array(0, c(nw, NR, NG+1))
    for (j in seq_len(NG+1)) { X <- cbind(1, Q[, j]-mean(Q[, j]), Zb); XX <- crossprod(X); XY <- crossprod(X, Y); E <- Y; for (i in ms) { xi <- X[i, , drop = FALSE]; E[i, ] <- Y[i, , drop = FALSE]-xi %*% solve(XX-crossprod(xi), XY-crossprod(xi, Y[i, , drop = FALSE])) }; SW[, , j] <- rowsum(E^2, wk) }
    R <- sqrt(colSums(SW)/length(y)); RL[[paste(cs, tr, sep = "|")]] <- R[, seq_len(NG)]/R[, NG+1]; R <- R[, seq_len(NG)]; est <- GRID[max.col(-R, "first")]
    bd <- vapply(seq_len(NBAND), function(r) { B <- sqrt((W %*% SW[, r, seq_len(NG)])/nW); D <- B-B[, which.min(R[r, ])]; ok <- which(apply(D, 2, function(v) sort(v, partial = 11)[11]) <= 0); GRID[range(ok)] }, numeric(2)); lw <- bd[1, ]; up <- bd[2, ]   # 11th of 401 = 2.5%
    tv <- suppressWarnings(as.numeric(tr)); ob <- obs[[if (cs %in% as_none) "none" else "growth"]]
    out[[length(out)+1]] <- data.table(site = n, case = cs, true_midpoint = tr, days = nrow(d), noise_sd = sd(e), median_estimate = median(est), lo = quantile(est, .025), hi = quantile(est, .975), at_or_below_0.15 = mean(est <= .1501), at_or_below_0.20 = mean(est <= .2001), within_0.02 = if (is.na(tv)) NA_real_ else mean(abs(est-tv) <= .0201),
      upper_bound_median = median(up), upper_bound_below_truth = if (is.na(tv)) NA_real_ else mean(up < tv-1e-6), upper_bound_none = mean(up > .3199), lower_bound_above_0.15 = mean(lw > .1501), observed_estimate = ob, as_low_as_observed = mean(est <= ob+1e-6)) }
  list(t = rbindlist(out), R = RL) }
t0 <- Sys.time(); r <- mclapply(names(S), one, mc.cores = 4, mc.preschedule = FALSE); bad <- vapply(r, inherits, TRUE, "try-error"); if (any(bad)) stop(r[[which(bad)[1]]]); RR <- lapply(r, `[[`, "R"); r <- rbindlist(lapply(r, `[[`, "t")); print(Sys.time()-t0)
num <- names(r)[sapply(r, is.double)]; r[, (num) := lapply(.SD, signif, 5), .SDcols = num]; fwrite(r, file.path(OUT, "recovery_test.csv"))
sh <- function(tr) { x <- r[true_midpoint == tr & !grepl("^fixed", case)]; x[, v := sprintf("%.3f (%.3f-%.3f) %2.0f%%", median_estimate, lo, hi, 100*at_or_below_0.20)]; dcast(x, factor(site, names(S))~factor(case, unique(case)), value.var = "v") }
for (tr in names(TRUTH)) { cat("\n== True midpoint", tr, ": median estimate (95% range), share at 0.20 or lower\n"); print(sh(tr)) }
cat("\n== True 0.25: share of simulations with an estimate as low as the observed one\n"); print(dcast(r[true_midpoint == "0.25"], factor(site, names(S))+observed_estimate~factor(case, unique(case)), value.var = "as_low_as_observed"))
cat("\n== Fixed growth, true 0.25\n"); print(dcast(r[grepl("^fixed", case)][, v := sprintf("%.3f (%.3f-%.3f) %2.0f%%", median_estimate, lo, hi, 100*at_or_below_0.20)], factor(site, names(S))~case, value.var = "v"))
cat("\n== Noise only: within 0.02 um, and upper bound below the true value\n"); print(dcast(r[case == "noise only" & true_midpoint != "none"][, v := sprintf("%2.0f%% / %2.0f%%", 100*within_0.02, 100*upper_bound_below_truth)], factor(site, names(S))~true_midpoint, value.var = "v"))
cat("\n== True 0.25: upper bound below the true value, by case\n"); print(dcast(r[true_midpoint == "0.25"], factor(site, names(S))~factor(case, unique(case)), value.var = "upper_bound_below_truth"))
# ---- ADDED: the same sensor and the same errors at every site, one midpoint from all places together (as in step 2)
PL <- sub(",.*", "", names(S)); PO <- fread(file.path(OUT, "pooled_midpoint.csv"))[version == "main" & model == 1, .(best = best[1]), by = growth]
pooled <- rbindlist(lapply(names(RR[[1]]), function(k) { v <- strsplit(k, "|", fixed = TRUE)[[1]]; M <- Reduce(`+`, lapply(unique(PL), function(p) Reduce(`+`, lapply(which(PL == p), function(i) RR[[i]][[k]]))/sum(PL == p))); est <- GRID[max.col(-M, "first")]; ig <- grepl("ignored", v[1]); ob <- PO[growth == !ig, best]
  data.table(case = v[1], true_midpoint = v[2], analyst_models_growth = !ig, median_estimate = median(est), lo = quantile(est, .025), hi = quantile(est, .975), at_or_below_0.20 = mean(est <= .2001), observed_estimate = ob, as_low_as_observed = mean(est <= ob+1e-6)) }))
fwrite(pooled, file.path(OUT, "recovery_test_all_places.csv")); cat("\n== ADDED: all places together, same errors everywhere\n"); print(pooled[order(true_midpoint)])
