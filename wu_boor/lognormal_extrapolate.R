# lognormal_extrapolate.R   Extend a particle size distribution above the largest measured size.
# One method for ASCENT, JPL and Wu and Boor. Base R only; reads no files; changes no measured bin.
#
#   source("lognormal_extrapolate.R")
#   x <- extend_dist(N, lo, hi, method = "B1", from = 0.15, cut = 0.81, top = 2.5)      # one distribution
#   X <- extend_many(Nmat, lo, hi, method = "B1", ..., out = c(0.8, 1, 1.6, 2.5))        # one row per hour or day
#   N        particles per bin (any concentration unit). From dN/dlogDp: N <- dNdlogDp * log10(hi / lo)
#   lo, hi   bin edges, um, increasing, bins may have unequal widths. Drop missing bins; do not set them to zero.
#   from     smallest size used in the fit (0.15 for an SMPS, 0.25 for JPL's optical counter)
#   cut      largest size used. Bins whose middle is above it are ignored; the extension starts at the upper
#            edge of the last bin used (returned as cut), so nothing is counted twice.
#   Methods  "A"  no extension
#            "B1" one lognormal volume mode fitted to from..cut and continued      (approach B)
#            "B2" the same with two modes                                          (approach B)
#            "C"  one fitted mode of limited width plus an ASSUMED coarse mode: volume k times the measured
#                 volume, median Dc, spread sigma_c. Defaults come from Wu and Boor (2021) alone (WB_PRIOR).
# Bins are fitted by integrating the mode over each bin, in volume terms.
# Result: missing = share of volume (smallest bin to top) above cut; above1 = share above 1 um; Vobs, Vext;
#   modes (volume amount, dg, sigma); r2 of the fit; ok = FALSE for a poor fit (r2 < 0.9), a fit stuck at a
#   limit, or too few bins; D_ext, v_ext (dV/dlnD), dln_ext = the extension on a fine grid.
# ext_bins(x, edges) gives volume and counts in any bins above cut; response_full(x, N, lo, hi, f) gives the
# response per unit volume for a curve f(D in um), measured bins plus extension.

WB_PRIOR <- list(sigma_max = 2, k = 0.5, Dc = 2, sigma_c = 2)   # chosen on all 109 distributions, wu_boor_extrapolation.R

.lnm  <- function(D, dg, s) exp(-0.5 * (log(D / dg) / log(s))^2) / (sqrt(2 * pi) * log(s))   # dV/dlnD, unit volume
.cube <- function(lo, hi) (hi^3 - lo^3) / (3 * log(hi / lo))                                 # mean D^3, even in ln D
.cnt  <- function(lo, hi, dg, s) { L <- log(s); m <- log(dg) - 3 * L^2                        # counts of a unit-volume mode
  6 / pi * exp(-3 * log(dg) + 4.5 * L^2) * (pnorm((log(hi) - m) / L) - pnorm((log(lo) - m) / L)) }
.tmpl <- function(lo, hi, dg, s) .cnt(lo, hi, dg, s) * pi / 6 * .cube(lo, hi) / log(hi / lo)  # as dV/dlnD per bin

.starts <- function(lo, hi, n, smax, dr, smin) { G <- expand.grid(dg = exp(seq(log(dr[1]), log(dr[2]), length.out = if (n == 1) 40 else 14)),
    s = exp(seq(log(smin), log(smax), length.out = if (n == 1) 24 else 8)))
  T0 <- t(mapply(function(a, b) .tmpl(lo, hi, a, b), G$dg, G$s)); w <- log(hi / lo); Tw <- sweep(T0, 2, w, `*`)
  list(G = G, Tw = Tw, TT = rowSums(Tw * T0), C = if (n == 2) Tw %*% t(T0)) }

fit_modes <- function(lo, hi, v, n = 1, sigma_max = 4, dg_range = c(0.05, 2), sigma_min = 1.15, S = NULL) {
  w <- log(hi / lo); if (is.null(S)) S <- .starts(lo, hi, n, sigma_max, dg_range, sigma_min); G <- S$G; TT <- S$TT; Tv <- as.vector(S$Tw %*% v)
  LB <- rep(c(log(dg_range[1]), log(log(sigma_min))), n); UB <- rep(c(log(dg_range[2]), log(log(sigma_max))), n); sc <- sum(w * v^2)
  amt <- function(p) { X <- sapply(seq_len(n), function(j) .tmpl(lo, hi, exp(p[2 * j - 1]), exp(exp(p[2 * j])))); X[!is.finite(X)] <- 0; b <- colSums(w * X * v); A <- crossprod(X * w, X)
    a <- if (n == 1) (if (A[1, 1] > 0) max(0, b / A[1, 1]) else 0) else tryCatch(as.vector(solve(A, b)), error = function(e) c(-1, -1))
    if (n == 2 && any(a < 0)) { z <- ifelse(diag(A) > 0, pmax(0, b / diag(A)), 0); a <- if (z[1] * b[1] > z[2] * b[2]) c(z[1], 0) else c(0, z[2]) }
    list(a = a, sse = sum(w * (v - as.vector(X %*% a))^2)) }
  best1 <- which.max(ifelse(Tv > 0 & TT > 0, Tv^2 / TT, -1)); k <- rep(best1, n)
  if (n == 2) { det <- outer(TT, TT) - S$C^2; a1 <- (outer(Tv, TT) - S$C * rep(Tv, each = length(Tv))) / det; a2 <- t(a1)
    gain <- a1 * Tv + a2 * rep(Tv, each = length(Tv)); gain[!is.finite(gain) | a1 < 0 | a2 < 0 | det < 1e-6 * outer(TT, TT)] <- -Inf
    if (any(gain > -Inf)) k <- arrayInd(which.max(gain), dim(gain))[1, ] }
  o <- optim(pmin(pmax(as.vector(rbind(log(G$dg[k]), log(log(G$s[k])))), LB), UB), function(p) amt(p)$sse / sc, method = "L-BFGS-B", lower = LB, upper = UB, control = list(factr = 1e5, maxit = 200))
  s <- amt(o$par); j <- 2 * seq_len(n); used <- s$a > 0; edge <- abs(o$par - LB) < 1e-3 | abs(o$par - UB) < 1e-3
  list(modes = data.frame(amount = s$a, dg = exp(o$par[j - 1]), sigma = exp(exp(o$par[j])))[used, , drop = FALSE],
       r2 = 1 - s$sse / sum(w * (v - weighted.mean(v, w))^2), limit = any(edge[rep(used, each = 2)])) }

extend_dist <- function(N, lo, hi, method = c("B1", "B2", "C", "A"), from = 0.15, cut = 0.81, top = 2.5, prior = WB_PRIOR, sigma_max = 4, S = NULL) {
  method <- match.arg(method); stopifnot(length(N) == length(lo), length(lo) == length(hi), all(hi > lo), !is.unsorted(lo))
  seen <- sqrt(lo * hi) < cut & is.finite(N); lo <- lo[seen]; hi <- hi[seen]; N <- N[seen]; edge <- max(hi); Vb <- N * pi / 6 * .cube(lo, hi); Vobs <- sum(Vb)
  v <- Vb / log(hi / lo); on <- sqrt(lo * hi) >= from; f <- list(modes = NULL, r2 = NA_real_, limit = FALSE); ok <- TRUE
  if (method != "A") { if (sum(on) < 5 || !(sum(v[on]) > 0)) { method <- "A"; ok <- FALSE } else if (method == "C") { stopifnot(!anyNA(unlist(prior)))
      vc <- prior$k * Vobs * .tmpl(lo[on], hi[on], prior$Dc, prior$sigma_c); f <- fit_modes(lo[on], hi[on], pmax(v[on] - vc, 0), 1, prior$sigma_max, S = S)
      f$limit <- FALSE; f$modes <- rbind(f$modes, data.frame(amount = prior$k * Vobs, dg = prior$Dc, sigma = prior$sigma_c)) } else
      f <- fit_modes(lo[on], hi[on], v[on], if (method == "B2") 2 else 1, sigma_max, S = S)
    if (ok) ok <- isTRUE(f$r2 >= 0.9) && !f$limit }
  h <- log(top / edge) / 200; D <- exp(log(edge) + (seq_len(200) - 0.5) * h); ve <- numeric(200)
  if (ok || method != "A") for (i in seq_len(NROW(f$modes))) ve <- ve + f$modes$amount[i] * .lnm(D, f$modes$dg[i], f$modes$sigma[i])
  Vext <- sum(ve) * h
  list(method = method, missing = Vext / (Vobs + Vext), above1 = if (edge <= 1.001) sum(ve[D >= 1]) * h / (Vobs + Vext) else NA, Vobs = Vobs, Vext = Vext,
       cut = edge, top = top, r2 = f$r2, ok = ok, limit = f$limit, modes = f$modes, D_ext = D, v_ext = ve, dln_ext = h) }

ext_bins <- function(x, edges) { stopifnot(min(edges) >= x$cut * 0.999, max(edges) <= x$top * 1.001); b <- cut(x$D_ext, edges, include.lowest = TRUE, labels = FALSE)
  s <- function(z) vapply(seq_len(length(edges) - 1), function(i) sum(z[which(b == i)]) * x$dln_ext, 0); data.frame(lo = edges[-length(edges)], hi = edges[-1], volume = s(x$v_ext), count = s(x$v_ext * 6 / pi / x$D_ext^3)) }

response_full <- function(x, N, lo, hi, f) { s <- sqrt(lo * hi) < x$cut & is.finite(N); lo <- lo[s]; hi <- hi[s]
  (sum(N[s] * pi / 6 * .cube(lo, hi) * f(sqrt(lo * hi))) + sum(x$v_ext * f(x$D_ext)) * x$dln_ext) / (x$Vobs + x$Vext) }

extend_many <- function(Nmat, lo, hi, method = "B1", from = 0.15, cut = 0.81, top = 2.5, prior = WB_PRIOR, out = NULL, f = NULL, cores = 1) {
  Nmat <- as.matrix(Nmat); on <- sqrt(lo * hi) < cut & sqrt(lo * hi) >= from; full <- method != "A" && sum(on) >= 5
  S <- if (full) .starts(lo[on], hi[on], if (method == "B2") 2 else 1, if (method == "C") prior$sigma_max else 4, c(0.05, 2), 1.15)
  one <- function(i) { x <- extend_dist(Nmat[i, ], lo, hi, method, from, cut, top, prior, S = if (all(is.finite(Nmat[i, on]))) S)
    m <- x$modes; r <- data.frame(row = i, missing = x$missing, above1 = x$above1, Vobs = x$Vobs, Vext = x$Vext, r2 = x$r2, ok = x$ok, dg = if (NROW(m)) m$dg[1] else NA, sigma = if (NROW(m)) m$sigma[1] else NA)
    if (!is.null(f)) r$response <- response_full(x, Nmat[i, ], lo, hi, f)
    if (!is.null(out)) { e <- ext_bins(x, out); r[paste0("vol_", out[-length(out)], "_", out[-1])] <- as.list(e$volume); r[paste0("n_", out[-length(out)], "_", out[-1])] <- as.list(e$count) }; r }
  do.call(rbind, if (cores > 1) parallel::mclapply(seq_len(nrow(Nmat)), one, mc.cores = cores) else lapply(seq_len(nrow(Nmat)), one)) }
