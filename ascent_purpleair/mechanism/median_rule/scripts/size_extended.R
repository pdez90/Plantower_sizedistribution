# size_extended.R (K3): recalculates size predictors when measured ASCENT sizes are extended to the aerodynamic PM2.5 cutoff. It contains NO extrapolation.
# extend_predictors(um, N, ext, density, shape, version)
#   um, N    measured bin midpoints (um) and particle number per bin (hours x bins), bins 1/128 of a decade wide
#   ext      NULL, or the ADDED bins only: list(um = midpoints, dlog = width in log10 (one value or one per bin), N = hours x added bins, number per bin)
#   density, shape   set the physical diameter of the cutoff (particle_diameters.R). The mobility diameter is taken as volume-equivalent
# Added bins must start at the measured top edge (0.806 um) without gap or overlap. A bin that crosses the cutoff is counted in proportion to its log width.
# Returns per hour: volume (um3/cm3), mass (ug/m3 at the given density), response (um^-1, per particle volume), mmd_um (physical),
#   frac_gt1_physical, frac_gt1_aero (share of mass above 1 um), share_added (share of volume from added bins, within the cutoff)
SX <- "./ascent_purpleair/mechanism/median_rule/scripts/"; source(paste0(SX,"response_shared.R")); source(paste0(SX,"particle_diameters.R"))
extend_predictors <- function(um, N, ext = NULL, density = 1.65, shape = 1, version = "fig5", cutoff_aero = 2.5) {
  lo <- log10(um) - 1/256; hi <- log10(um) + 1/256; top <- max(hi); cut <- log10(ve_from_aero(cutoff_aero, density, shape)); D <- um; A <- N; added <- rep(FALSE, length(um)); L <- lo; H <- hi
  if (!is.null(ext)) { w <- rep_len(ext$dlog, length(ext$um)); l2 <- log10(ext$um) - w/2; h2 <- log10(ext$um) + w/2; o <- order(l2); l2 <- l2[o]; h2 <- h2[o]; M <- ext$N[, o, drop = FALSE]
    stopifnot(nrow(M) == nrow(N), all(is.finite(M)), all(M >= 0), abs(l2[1] - top) < 1e-3, max(h2) >= cut, all(abs(l2[-1] - h2[-length(h2)]) < 1e-6)); D <- c(um, ext$um[o]); A <- cbind(N, M); added <- c(added, rep(TRUE, length(l2))); L <- c(lo, l2); H <- c(hi, h2) }
  inside <- function(x) pmin(1, pmax(0, (x - L) / (H - L))); k <- inside(cut); V <- sweep(A, 2, pi/6 * D^3 * k, `*`); tot <- rowSums(V); C <- V[, order(L), drop = FALSE]; oL <- L[order(L)]; oH <- H[order(L)]
  C <- C %*% upper.tri(diag(ncol(C)), TRUE) / tot; j <- pmin(rowSums(C < .5) + 1, ncol(C)); i <- seq_along(tot); b <- ifelse(j > 1, C[cbind(i, pmax(j - 1, 1))], 0); mm <- 10^(oL[j] + (oH[j] - oL[j]) * (.5 - b) / (C[cbind(i, j)] - b))
  above <- function(x) as.vector(V %*% (1 - pmin(1, inside(log10(x)) / pmax(k, 1e-12)))) / tot
  data.frame(volume = tot, mass = tot * density, response = as.vector(V %*% response_shared(D, version)) / tot, mmd_um = mm, frac_gt1_physical = above(1), frac_gt1_aero = above(ve_from_aero(1, density, shape)), share_added = rowSums(V[, added, drop = FALSE]) / tot)
}
