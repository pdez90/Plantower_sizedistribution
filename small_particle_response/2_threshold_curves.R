# Step 2. Models 1 and 2 at every site: error against midpoint, bounds, fair scoring and transfer. Follows plan.md.
# Rscript 2_threshold_curves.R <sites.rds> <results folder>
a0 <- commandArgs(FALSE); HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", a0, value = TRUE)))); source(file.path(HERE, "functions.R"))
a <- commandArgs(TRUE); Z <- readRDS(a[1]); OUT <- a[2]; S <- Z$S; K <- Z$K; SN <- names(S); w <- function(x, f) fwrite(x[, lapply(.SD, function(v) if (is.double(v)) signif(v, 6) else v)], file.path(OUT, f)); options(width = 220, datatable.print.nrows = 300)
PLACE <- setNames(sub(",.*", "", SN), SN); mc <- function(x, f) mclapply(x, f, mc.cores = 4, mc.preschedule = FALSE)
chk <- function(l) { bad <- vapply(l, inherits, TRUE, "try-error"); if (any(bad)) stop(l[[which(bad)[1]]]); l }
dayset <- function(n, all = FALSE) { s <- S[[n]]; d <- days(list(h = copy(s$h)), if (!all && !is.null(s$h$main)) s$h$main else NULL); if (n == "Table Mountain" && !all) d <- d[b550 >= 5]; d[] }
DD <- lapply(setNames(SN, SN), dayset); for (n in SN) cat(n, nrow(DD[[n]]), "days,", uniqueN(DD[[n]]$mon), "months,", uniqueN(DD[[n]]$wk), "weeks\n")
# ---- configurations
gl <- function(n) list(k = S[[n]]$kappa, dT = 4.8)
CF <- list(list(id = "main", model = 1, w = .01), list(id = "main", model = 2, w = .01), list(id = "w 0.005", model = 1, w = .005), list(id = "w 0.02", model = 1, w = .02), list(id = "w 0.04", model = 1, w = .04), list(id = "slope 1", model = 1, w = .01, slope1 = TRUE),
  list(id = "diameters x 1.1", model = 1, w = .01, scale = 1.1), list(id = "diameters x 0.9", model = 1, w = .01, scale = .9), list(id = "full size range", model = 1, w = .01, hi = .81), list(id = "all days", model = 1, w = .01, all = TRUE), list(id = "laser +3.2 C", model = 1, w = .01, dT = 3.2),
  list(id = "ADDED: diameters x 1.1, kappa x 1.5, laser +3.2 C", model = 1, w = .01, scale = 1.1, dT = 3.2, kf = 1.5))
J <- CJ(ci = seq_along(CF), n = SN, gr = c(FALSE, TRUE), sorted = FALSE); J[, id := sapply(CF[ci], `[[`, "id")]
J <- J[!(id %in% c("full size range", "all days") & !(n %in% c("Rubidoux", "Look Rock", "South DeKalb", "Table Mountain"))) & !(grepl("laser", id) & !gr)]
run <- function(i) { q <- J[i]; cf <- CF[[q$ci]]; s <- S[[q$n]]; d <- if (isTRUE(cf$all)) dayset(q$n, TRUE) else DD[[q$n]]; g <- if (q$gr) { x <- gl(q$n); if (!is.null(cf$dT)) x$dT <- cf$dT; if (!is.null(cf$kf)) x$k <- x$k*cf$kf; x } else NULL
  H <- hourly(s, cf$model, cf$w, g, if (is.null(cf$scale)) 1 else cf$scale, hi = if (is.null(cf$hi)) HI else cf$hi); Q <- daily(s, d, H); y <- log(d$pa); E <- lomo(base(d), Q, y, d$mon, isTRUE(cf$slope1)); list(Q = Q, E = E, y = y, d = d) }
t0 <- Sys.time(); R <- chk(mc(seq_len(nrow(J)), run)); print(Sys.time()-t0)
curve <- rbindlist(lapply(seq_len(nrow(J)), function(i) { r <- R[[i]]; B <- boot(r$E, r$d$wk); v <- rms(r$E); D <- B-B[, "B"]; data.table(version = J$id[i], model = CF[[J$ci[i]]]$model, site = J$n[i], growth = J$gr[i], days = nrow(r$d), curve = CN, D50 = c(NA, NA, GRID), RMSE = v, R2 = r2(r$E, r$y), minus_none = v-v["B"], lo = apply(D, 2, quantile, .025), hi = apply(D, 2, quantile, .975)) }))
w(curve, "curves.csv")
bounds <- rbindlist(lapply(seq_len(nrow(J)), function(i) { r <- R[[i]]; k <- -(1:2); v <- rms(r$E)[k]; B <- boot(r$E, r$d$wk)[, k]; b <- band(v, B); data.table(version = J$id[i], model = CF[[J$ci[i]]]$model, site = J$n[i], growth = J$gr[i], days = nrow(r$d), best = GRID[b["best"]], lowest = GRID[b["first"]], highest = GRID[b["last"]], RMSE_best = min(v), R2_A = r2(r$E, r$y)["A"], R2_B = r2(r$E, r$y)["B"], R2_best = max(r2(r$E, r$y)[k])) }))
w(bounds, "midpoint_ranges.csv"); cat("\n== Midpoints: best, and range not distinguishable from the best\n"); print(bounds[version == "main", lapply(.SD, function(v) if (is.double(v)) round(v, 3) else v)]); cat("\n== Sensitivity\n"); print(dcast(bounds[model == 1, .(version, site, growth, x = sprintf("%.3f (%.3f-%.3f)", best, lowest, highest))], site+growth~version, value.var = "x"))
# ---- fair scoring: midpoint chosen inside the training months
IX <- function(id0, m, g) sapply(SN, function(n) which(J$id == id0 & sapply(CF[J$ci], `[[`, "model") == m & J$n == n & J$gr == g))
nested <- function(r) { d <- r$d; Zb <- base(d); y <- r$y; e <- numeric(nrow(d)); pick <- c(); for (m in unique(d$mon)) { i <- which(d$mon != m); v <- rms(lomo(Zb[i, ], r$Q[i, -(1:2)], y[i], d$mon[i])); p <- which.min(v)+2; pick[m] <- GRID[p-2]; e[d$mon == m] <- r$E[d$mon == m, p] }; list(e = e, pick = pick) }
pd <- function(E, d, nm) { v <- rms(E); B <- boot(E, d$wk); rbindlist(lapply(nm, function(z) { x <- B[, z[1]]-B[, z[2]]; data.table(first = z[1], second = z[2], RMSE_first = v[z[1]], RMSE_second = v[z[2]], diff = v[z[1]]-v[z[2]], lo = quantile(x, .025), hi = quantile(x, .975)) })) }
FQ <- CJ(m = 1:2, g = c(FALSE, TRUE), n = SN, sorted = FALSE)
fair <- chk(mc(seq_len(nrow(FQ)), function(i) { q <- FQ[i]; r <- R[[IX("main", q$m, q$g)[[q$n]]]]; z <- nested(r); E <- cbind(A = r$E[, "A"], B = r$E[, "B"], est = z$e); cbind(q, days = nrow(E), chosen_min = min(z$pick), chosen_median = median(z$pick), chosen_max = max(z$pick), pd(E, r$d, list(c("est", "A"), c("est", "B"), c("B", "A")))) }))
fair <- rbindlist(fair); setnames(fair, c("m", "g", "n"), c("model", "growth", "site")); w(fair, "estimated_within_site.csv"); cat("\n== Midpoint chosen without the excluded month\n"); print(fair[, lapply(.SD, function(v) if (is.double(v)) round(v, 3) else v)])
# ---- between sites
rel <- function(ix, places) { v <- sapply(ix, function(i) { x <- rms(R[[i]]$E); x[-(1:2)]/x["B"] }); g <- PLACE[names(ix)]; pm <- sapply(unique(g[g %in% places]), function(p) rowMeans(v[, g == p, drop = FALSE])); rowMeans(pm) }
tr <- rbindlist(lapply(1:2, function(m) rbindlist(lapply(c(FALSE, TRUE), function(g) { ix <- IX("main", m, g); all <- unique(PLACE); rbindlist(lapply(SN, function(n) { sets <- list(London = "London", `all other places` = setdiff(all, PLACE[n])); if (PLACE[n] == "London") sets <- sets[2]
  rbindlist(lapply(names(sets), function(t) { p <- which.min(rel(ix, sets[[t]])); r <- R[[ix[[n]]]]; E <- r$E[, c("A", "B")]; E <- cbind(E, est = r$E[, p+2]); cbind(data.table(model = m, growth = g, chosen_from = t, site = n, midpoint = GRID[p]), pd(E, r$d, list(c("est", "A"), c("est", "B")))) })) })) }))))
w(tr, "midpoint_between_sites.csv"); cat("\n== Midpoint carried between sites\n"); print(tr[, lapply(.SD, function(v) if (is.double(v)) round(v, 3) else v)])
PQ <- unique(J[!(id %in% c("full size range", "all days")), .(id, m = sapply(CF[ci], `[[`, "model"), g = gr)])      # main: planned; the other versions: ADDED
pool <- rbindlist(chk(mc(seq_len(nrow(PQ)), function(i0) { m <- PQ$m[i0]; g <- PQ$g[i0]; ix <- IX(PQ$id[i0], m, g); p <- unique(PLACE); v <- rel(ix, p)
  B <- lapply(ix, function(i) { x <- boot(R[[i]]$E, R[[i]]$d$wk, 5000, seed = i); x[, -(1:2)]/x[, 2] }); f <- PLACE[names(ix)]; BM <- Reduce(`+`, lapply(p, function(q) Reduce(`+`, B[f == q])/sum(f == q)))/length(p); b <- band(v, BM)
  Bp <- which.min(v); data.table(version = PQ$id[i0], model = m, growth = g, D50 = GRID, relative_RMSE = v, lo = apply(BM, 2, quantile, .025), hi = apply(BM, 2, quantile, .975), best = GRID[Bp], lowest = GRID[b["first"]], highest = GRID[b["last"]]) })))
w(pool, "pooled_midpoint.csv"); cat("\n== All places together\n"); print(unique(pool[, .(version, model, growth, best, lowest, highest)])); print(dcast(pool[version == "main"], D50~model+growth, value.var = "relative_RMSE")[, lapply(.SD, round, 4)])
# ---- Model 2 against Model 1: same days, same optics, only the threshold differs
cmp <- function(n, g, comp) { s <- S[[n]]; d <- DD[[n]]; idx <- NULL; if (comp) { cc <- K[[n]]; if (is.null(cc)) return(NULL); v <- cbind(cc$org/1.4, cc$so4*132.14/96.06/1.77, cc$no3*80.04/62/1.72, if (all(is.na(cc$bc))) 0 else cc$bc/1.8); f <- v/rowSums(v); cc <- data.table(day = cc$day, n = as.vector(f %*% c(1.5, 1.53, 1.55, 1.85)), k = as.vector(f %*% c(0, 0, 0, .71)), kap = as.vector(f %*% c(.15, .5, .6, 0))); cc <- cc[is.finite(n)]; d <- d[day %in% cc$day]
    i <- match(s$h$day, cc$day); o <- !is.na(i); s <- list(h = s$h[o], X = s$X[o, ], D = s$D, kappa = s$kappa); idx <- cc[i[o]] }
  gg <- if (g) list(k = if (comp) idx$kap else s$kappa) else NULL; y <- log(d$pa); q <- lapply(1:2, function(m) daily(s, d, hourly(s, m, .01, gg, idx = idx))); E <- lapply(q, function(Q) lomo(base(d), Q, y, d$mon)); r <- lapply(1:2, function(m) list(d = d, Q = q[[m]], E = E[[m]], y = y)); N <- lapply(r, nested)
  k <- -(1:2); b <- sapply(E, function(e) which.min(rms(e[, k]))); EE <- cbind(M1 = N[[1]]$e, M2 = N[[2]]$e); x <- pd(EE, d, list(c("M2", "M1")))
  cbind(data.table(site = n, growth = g, index = if (comp) "daily composition" else "1.52", days = nrow(d), best_M1 = GRID[b[1]], best_M2 = GRID[b[2]], RMSE_none = rms(E[[1]])["B"]), x[, .(RMSE_M1 = RMSE_second, RMSE_M2 = RMSE_first, M2_minus_M1 = diff, lo, hi)]) }
q <- CJ(n = SN, g = c(FALSE, TRUE), c = c(FALSE, TRUE), sorted = FALSE); M2 <- rbindlist(chk(mc(seq_len(nrow(q)), function(i) cmp(q$n[i], q$g[i], q$c[i])))); w(M2, "model2_minus_model1.csv"); cat("\n== Model 2 against Model 1\n"); print(M2[, lapply(.SD, function(v) if (is.double(v)) round(v, 4) else v)])
saveRDS(list(J = J, CF = CF, DD = DD), file.path(dirname(a[1]), "days.rds"))
