# Shared functions: optics, response curves, daily signals, month-by-month prediction, week resampling.
# Every interval of an observed difference comes in two kinds, from the same 2,000 resamples of weeks. refit: all models fitted again in every resample (the paper uses these); fixed: predictions of the excluded months kept, for comparison. See ../R/refitted_rmse.R.
suppressMessages({library(data.table); library(parallel)}); setDTthreads(1); source(file.path(HERE, "../R/refitted_rmse.R")); NBOOT <- 2000   # HERE: this folder, set by the script that loads this file
LO <- .0165; HI <- .6045; GRID <- seq(.05, .32, by = .005); M0 <- complex(real = 1.52, imaginary = .002); NW <- 1.33
qsca <- function(D, m = M0, lam = .657) vapply(D, function(d) {
  x <- pi*d/lam; mx <- m*x; N <- as.integer(x+4*x^(1/3)+2); nd <- as.integer(max(N, Mod(mx))+16)
  L <- complex(nd+1); for (n in nd:1) L[n] <- n/mx-1/(L[n+1]+n/mx)
  p0 <- cos(x); p1 <- sin(x); c0 <- -sin(x); c1 <- cos(x); q <- 0
  for (n in 1:N) { p <- (2*n-1)*p1/x-p0; cc <- (2*n-1)*c1/x-c0; xi <- complex(real = p, imaginary = -cc); xi1 <- complex(real = p1, imaginary = -c1)
    ta <- L[n+1]/m+n/x; tb <- L[n+1]*m+n/x; a <- (ta*p-p1)/(ta*xi-xi1); b <- (tb*p-p1)/(tb*xi-xi1)
    q <- q+(2*n+1)*(Mod(a)^2+Mod(b)^2); p0 <- p1; p1 <- p; c0 <- c1; c1 <- cc }
  2*q/x^2 }, 0)
stopifnot(abs(qsca(10*.657/pi, complex(real = 1.5, imaginary = 0))-2.8820) < 1e-3)                 # published value
csca <- function(D, m = M0) pi/4*D^2*qsca(D, m)
Sf <- function(d) ifelse(d < .3, 1, exp(approx(log(c(.3,.4,.7,1,2,10)), log(c(1,.724,.34,.135,.047,.01)), log(d), rule = 2)$y))
Pf <- function(d) approx(c(.20,.22,.24,.25,.26,.28,.30), c(.01,.08,.30,.48,.70,.90,1), d, yleft = 0, yright = 1)$y
# response below 0.30 um: columns = A (Figure 5), B (none), then one column per midpoint. C = Csca of the particle, needed for Model 2.
QG <- csca(GRID); SLOPE <- (log(csca(GRID*1.001))-log(csca(GRID*.999)))/(.002*GRID)
Pmat <- function(D, C, model, w, grid = GRID, qg = QG, slope = SLOPE) { p <- if (model == 1) sapply(grid, function(d) plogis((D-d)/w)) else sapply(seq_along(grid), function(i) plogis((log(C)-log(qg[i]))/(w*slope[i])))
  cbind(A = Pf(D), B = 1, matrix(p, nrow = length(D))) }
CN <- c("A", "B", sprintf("%.3f", GRID))
es <- function(t) 6.112*exp(17.62*t/(243.12+t))
growth <- function(h, k, dT = 4.8) { aw <- pmin(h$vraw/es(h$otemp+dT)/100, .95); round((1+k*aw/(1-aw))^(1/3), 2) }        # diameter growth at the laser
# scattering cross-section for any index, from a table (used only with daily composition)
LG <- seq(log(.012), log(1.6), length.out = 140); TAB <- new.env()
ctab <- function(D, n, k) { key <- sprintf("%.3f_%.3f", n, k); if (is.null(TAB[[key]])) TAB[[key]] <- log(csca(exp(LG), complex(real = n, imaginary = k))); exp(approx(LG, TAB[[key]], log(D))$y) }
# hourly signals. grow: NULL, list(k, dT), or list(fixed) for one growth factor in every hour. scale: true diameter / measured diameter. idx: NULL or per-hour dry index (n, k)
hourly <- function(s, model = 1, w = .01, grow = NULL, scale = 1, lo = LO, hi = HI, idx = NULL, cols = CN) { kb <- s$D >= lo & s$D <= hi; X <- s$X[, kb, drop = FALSE]; D <- s$D[kb]*scale; n <- nrow(X)
  g <- if (is.null(grow)) rep(1, n) else if (!is.null(grow$fixed)) rep(grow$fixed, n) else growth(s$h, grow$k, if (is.null(grow$dT)) 4.8 else grow$dT); o <- matrix(0, n, length(cols), dimnames = list(NULL, cols))
  key <- if (is.null(idx)) as.character(g) else paste(g, round(idx$n/.005)*.005, round(idx$k/.002)*.002)
  for (u in unique(key)) { j <- which(key == u); g0 <- g[j[1]]; f <- 1/g0^3; Dw <- D*g0
    C <- if (is.null(idx)) csca(Dw, M0*f+NW*(1-f)) else { v <- as.numeric(strsplit(u, " ")[[1]]); ctab(Dw, round((v[2]*f+NW*(1-f))/.002)*.002, round(v[3]*f/.001)*.001) }
    o[j, ] <- X[j, , drop = FALSE] %*% (C*Sf(Dw)*{ P <- Pmat(Dw, C, model, w); colnames(P) <- CN; P[, cols, drop = FALSE] }) }
  attr(o, "g") <- g; o }
MET <- c("rh", "rh2", "temp")
days <- function(s, keep = NULL) { h <- s$h; if (!is.null(keep)) h[!keep, day := NA]; d <- h[!is.na(day), c(.(nh = .N), lapply(.SD, mean)), by = day, .SDcols = intersect(c("pa", "ch", "ref", "rh", "temp", "b550"), names(h))][nh >= 18 & pa > 0]
  d[, `:=`(rh2 = rh^2, mon = format(day, "%Y-%m"), wk = as.integer(floor((as.integer(day)-4)/7)))]; setorder(d, day); d[] }
daily <- function(s, d, H) { i <- match(s$h$day, d$day); ok <- !is.na(i); log(rowsum(H[ok, , drop = FALSE], i[ok])/as.vector(table(i[ok]))) }       # ln of the daily mean signal, one row per day of d
# month-by-month prediction for every column of Q (ln signal) and every column of Y; returns days x (columns of Q) errors for a vector y
base <- function(d) scale(as.matrix(d[, ..MET]))
lomo <- function(Z, Q, y, mon, slope1 = FALSE) { E <- Q; ms <- split(seq_along(y), mon)
  for (j in seq_len(ncol(Q))) { X <- if (slope1) cbind(1, Z) else cbind(1, Q[, j]-mean(Q[, j]), Z); yy <- if (slope1) y-Q[, j] else y; XX <- crossprod(X); Xy <- crossprod(X, yy)
    for (i in ms) { x <- X[i, , drop = FALSE]; b <- solve(XX-crossprod(x), Xy-crossprod(x, yy[i])); E[i, j] <- yy[i]-x %*% b } }; E }
rms <- function(E) sqrt(colMeans(E^2)); r2 <- function(E, y) 1-colSums(E^2)/sum((y-mean(y))^2)
wkw <- function(wk, B, seed = 1) { set.seed(seed); n <- length(unique(wk)); t(rmultinom(B, n, rep(1, n))) }                # resampling weights, B x weeks
# resampled RMSE of every column of Q (ln signal) for the days d, both kinds; mix: midpoints chosen earlier, one column of Q per month; slope1: slope of ln signal fixed at 1
boot2 <- function(d, Q, y, seed = 1, mix = NULL, slope1 = FALSE) { W <- wkw(d$wk, NBOOT, seed); Z <- cbind(1, base(d)); if (!slope1) return(refitted_rmse(Z, Q, y, d$mon, d$wk, W, mix = mix))
  L <- lapply(seq_len(ncol(Q)), function(j) refitted_rmse(Z, Q[, j, drop = FALSE], y-Q[, j], d$mon, d$wk, W, none = TRUE)); o <- lapply(c(fixed = "fixed", refit = "refit"), function(k) { M <- sapply(L, function(l) l[[k]][, "none"]); colnames(M) <- colnames(Q); M }); o$est <- setNames(sapply(L, function(l) l$est[["none"]]), colnames(Q)); o$failed <- max(sapply(L, `[[`, "failed")); o }
# limits of both kinds for a function of the resampled RMSE: refit_lo, refit_hi, fixed_lo, fixed_hi
lim2 <- function(V, f) { r <- q95r(f(V$refit)); x <- q95r(f(V$fixed)); list(refit_lo = r[1], refit_hi = r[2], fixed_lo = x[1], fixed_hi = x[2]) }
# midpoints not distinguishable from the best: lower 2.5% limit of (RMSE - best RMSE) is at or below zero
band <- function(r, B) { b <- unname(which.min(r)); lo <- apply(B-B[, b], 2, quantile, .025, names = FALSE, na.rm = TRUE); ok <- lo <= 0; c(best = b, first = min(which(ok)), last = max(which(ok))) }
# the same for both kinds: best, and lowest and highest midpoint of the range. r: RMSE by midpoint; V: list with refit and fixed, midpoints only
range2 <- function(r, V) { a <- band(r, V$refit); b <- band(r, V$fixed); list(best = GRID[a["best"]], lowest_refit = GRID[a["first"]], highest_refit = GRID[a["last"]], lowest_fixed = GRID[b["first"]], highest_fixed = GRID[b["last"]]) }
mids <- function(V) lapply(V[c("refit", "fixed")], function(M) M[, -(1:2)])
