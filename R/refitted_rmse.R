# refitted_rmse.R: errors in excluded months, with two kinds of 95% interval from the same resampled weeks. No script of its own: loaded with source() by
#   common_model/common_model.R, small_particle_response/functions.R, london/7_attenuation_and_water_uptake.R, manchester/manchester_attenuation_and_growth.R
#   and ascent_purpleair/mechanism/primary_v3/scripts/03c_fixed_shapes.R. Tested by tests/test_refitted_rmse.R.
#
#   fixed: the predictions of the excluded months are kept and only the weeks are resampled. The uncertainty of the coefficients is left out, so the interval is too narrow.
#   refit: every model is also fitted again in every resample. All copies of an excluded month (or week) are left out together.
#
# Model for each column j of Q: y = a + (weather terms in Z) + b*Q[, j]. Z starts with a column of ones. group: the month (or week) that is excluded. week: the unit that is resampled.
# W: one row per resample, one column per week (weeks in increasing order), how often each week was drawn. weight: optional weight of each observation.
# none = TRUE adds a column "none" for the weather terms alone. mix: named list; each entry gives, for every group in increasing order, the column of Q to use (a choice made before, which is kept).
# Returns est (RMSE), fixed and refit (resamples x columns) and failed, the number of resamples in which a model could not be fitted (they are NA in refit).
refitted_rmse <- function(Z, Q, y, group, week, W, weight = NULL, none = FALSE, mix = NULL) {
  Q <- as.matrix(Q); if (is.null(colnames(Q))) colnames(Q) <- seq_len(ncol(Q)); J <- ncol(Q); wv <- if (is.null(weight)) rep(1, length(y)) else weight
  Z <- cbind(1, scale(as.matrix(Z)[, -1, drop = FALSE])); Q <- scale(Q, scale = FALSE); nm <- colnames(Q); y <- y-mean(y); p <- ncol(Z); wk <- match(week, sort(unique(week))); gr <- match(group, sort(unique(group))); G <- max(gr); stopifnot(ncol(W) == max(wk), all(is.finite(Q)), all(is.finite(Z)))
  # sums of products for every combination of week and group; everything below uses only these
  cell <- (gr-1)*ncol(W)+wk; id <- sort(unique(cell)); ci <- match(cell, id); cw <- (id-1) %% ncol(W)+1; cg <- (id-1) %/% ncol(W)+1
  P <- do.call(cbind, c(lapply(seq_len(p), function(a) Z[, a]*Z), lapply(seq_len(J), function(j) Q[, j]*Z), list(Z*y, Q^2, Q*y, y^2, 1))); P <- rowsum(P*wv, ci); at <- cumsum(c(0, p*p, p*J, p, J, J, 1, 1)); ix <- lapply(seq_len(7), function(i) (at[i]+1):at[i+1])
  part <- function(v) list(ZZ = matrix(v[ix[[1]]], p), ZQ = matrix(v[ix[[2]]], p), Zy = v[ix[[3]]], QQ = v[ix[[4]]], Qy = v[ix[[5]]], yy = v[ix[[6]]])
  fit <- function(s) { A <- tryCatch(solve(s$ZZ), error = function(e) NULL); if (is.null(A)) return(NULL); g0 <- as.vector(A %*% s$Zy); H <- A %*% s$ZQ; r <- s$QQ-colSums(s$ZQ*H); r[r <= 1e-10*abs(s$QQ)] <- NA; b <- (s$Qy-as.vector(crossprod(s$ZQ, g0)))/r; list(b = b, g = g0-H*rep(b, each = p), g0 = g0) }
  sse <- function(f, s) { v <- if (is.null(f)) rep(NA_real_, J) else s$yy-2*(colSums(f$g*s$Zy)+f$b*s$Qy)+colSums(f$g*(s$ZZ %*% f$g))+2*f$b*colSums(f$g*s$ZQ)+f$b^2*s$QQ; if (none) v <- c(v, if (is.null(f)) NA_real_ else s$yy-2*sum(f$g0*s$Zy)+sum(f$g0*(s$ZZ %*% f$g0))); v }
  pickm <- function(M, g) if (is.null(mix)) M else cbind(M, matrix(vapply(mix, function(m) M[, m[g]], numeric(nrow(M))), nrow = nrow(M))) # M: one row per resample or cell, all of group g
  allc <- colSums(P); f1 <- lapply(seq_len(G), function(g) fit(part(allc-colSums(P[cg == g, , drop = FALSE])))); E <- matrix(0, length(id), J+none+length(mix))
  for (g in seq_len(G)) { i <- which(cg == g); M <- t(vapply(i, function(c) sse(f1[[g]], part(P[c, ])), numeric(J+none))); if (J+none == 1) M <- matrix(M, ncol = 1); E[i, ] <- pickm(M, g) }
  K <- W[, cw, drop = FALSE]; n1 <- P[, at[8]]; nB <- as.vector(K %*% n1); TOT <- K %*% P; S <- matrix(0, nrow(W), ncol(E))
  for (g in seq_len(G)) { i <- which(cg == g); PG <- K[, i, drop = FALSE] %*% P[i, , drop = FALSE]; M <- t(vapply(seq_len(nrow(W)), function(b) if (PG[b, at[8]] == 0) numeric(J+none) else sse(fit(part(TOT[b, ]-PG[b, ])), part(PG[b, ])), numeric(J+none))); if (J+none == 1) M <- matrix(M, ncol = 1); S <- S+pickm(M, g) }
  cn <- c(nm, if (none) "none", names(mix)); o <- list(est = sqrt(colSums(E)/sum(n1)), fixed = sqrt((K %*% E)/nB), refit = sqrt(pmax(S, 0)/nB)); names(o$est) <- colnames(o$fixed) <- colnames(o$refit) <- cn; o$failed <- sum(rowSums(is.na(o$refit)) > 0); o }
# 95% limits of a set of resampled values; resamples that could not be fitted are left out
q95r <- function(v) quantile(v, c(.025, .975), names = FALSE, na.rm = TRUE)
# number of times each week is drawn: weeks sampled with replacement one resample after another, the same draws as sample.int(n, replace = TRUE) in a loop after set.seed(seed)
week_draws <- function(week, B = 2000, seed = 1) { n <- length(unique(week)); set.seed(seed); t(vapply(seq_len(B), function(b) tabulate(sample.int(n, replace = TRUE), n), numeric(n))) }
