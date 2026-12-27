# Response of the Plantower PMS5003 to particle size, rebuilt from the equations and measured
# laser geometry in Ouimette et al. (2024), https://doi.org/10.1080/02786826.2023.2285935
# Base R only. Nothing here uses PurpleAir data. Lengths in mm unless marked um.
#
#   pms_model(m)              optical model for refractive index m
#   model$efficiency(D)       scattering per unit volume x correctly sized fraction (their Fig. 5 idea)
#   model$apparent_mass(D)    redistribution: every detected particle is kept but given the volume
#                             of the size it appears to be, divided by its true volume
#   model$pulse_mass(D)       the same, also weighted by the chance of crossing the laser, which is
#                             larger for larger particles (Plantower's own correction is unknown)

LAMBDA_UM <- 0.657; W0 <- 0.0175; Z0 <- 0.288; POWER_W <- 2.36e-3
DIODE_DIST <- 1.8; DIODE_SIDE <- 2.73; Z_MAX <- 4; CHANNEL_AREA <- 8 * 5.8

# Mie amplitude functions |S1|^2, |S2|^2 at cos(theta) = mu, and the scattering efficiency
mie <- function(D_um, m, mu) {
  x <- pi * D_um / LAMBDA_UM; mx <- m * x
  n_max <- as.integer(x + 4 * x^(1/3) + 2)
  nd <- as.integer(max(n_max, Mod(mx)) + 16)
  L <- complex(nd + 1); for (n in nd:1) L[n] <- n / mx - 1 / (L[n + 1] + n / mx)
  p0 <- cos(x); p1 <- sin(x); c0 <- -sin(x); c1 <- cos(x)
  S1 <- S2 <- complex(length(mu)); q <- 0; pi0 <- numeric(length(mu)); pi1 <- rep(1, length(mu))
  for (n in seq_len(n_max)) {
    p <- (2 * n - 1) * p1 / x - p0; cc <- (2 * n - 1) * c1 / x - c0
    xi <- complex(real = p, imaginary = -cc); xi1 <- complex(real = p1, imaginary = -c1)
    ta <- L[n + 1] / m + n / x; tb <- L[n + 1] * m + n / x
    a <- (ta * p - p1) / (ta * xi - xi1); b <- (tb * p - p1) / (tb * xi - xi1)
    tau <- n * mu * pi1 - (n + 1) * pi0
    f <- (2 * n + 1) / (n * (n + 1))
    S1 <- S1 + f * (a * pi1 + b * tau); S2 <- S2 + f * (a * tau + b * pi1)
    q <- q + (2 * n + 1) * (Mod(a)^2 + Mod(b)^2)
    nx <- ((2 * n + 1) * mu * pi1 - (n + 1) * pi0) / n; pi0 <- pi1; pi1 <- nx
    p0 <- p1; p1 <- p; c0 <- c1; c1 <- cc
  }
  list(s1 = Mod(S1)^2, s2 = Mod(S2)^2, q = 2 * q / x^2)
}

pms_model <- function(m = complex(real = 1.52, imaginary = 0.002),
                      D = exp(seq(log(0.15), log(12), length.out = 260)), nz = 81, ng = 30) {
  # Photodiode grid and, for particles at each z on the beam axis, the angles to it (Eq. 4 to 11)
  g <- (seq_len(ng) - 0.5) / ng * DIODE_SIDE - DIODE_SIDE / 2; dA <- (DIODE_SIDE / ng)^2
  xd <- rep(g, ng); zd <- rep(g, each = ng)
  z <- seq(-Z_MAX, Z_MAX, length.out = nz); dz <- z[2] - z[1]
  k_mm <- 2 * pi / (LAMBDA_UM / 1000)
  I0 <- 2 * POWER_W / (pi * W0^2)                         # W per mm^2 at the focal point
  geo <- lapply(z, function(zp) {
    d2 <- xd^2 + DIODE_DIST^2 + (zd - zp)^2; d <- sqrt(d2)
    cos2phi <- DIODE_DIST^2 / (xd^2 + DIODE_DIST^2)
    list(mu = (zd - zp) / d, w1 = cos2phi * DIODE_DIST / d / (k_mm^2 * d2) * dA,
         w2 = (1 - cos2phi) * DIODE_DIST / d / (k_mm^2 * d2) * dA)
  })
  mu_grid <- cos(seq(0, pi, length.out = 721))
  G <- matrix(0, length(D), nz); Q <- numeric(length(D))  # power at full focal intensity
  for (i in seq_along(D)) {
    s <- mie(D[i], m, mu_grid); Q[i] <- s$q
    f1 <- approxfun(mu_grid, s$s1); f2 <- approxfun(mu_grid, s$s2)
    G[i, ] <- vapply(geo, function(e) I0 * sum(f1(e$mu) * e$w1 + f2(e$mu) * e$w2), 0)
  }
  peak <- G[, which.min(abs(z))]                           # power at the focal point
  ln <- function(v) approxfun(log(D), log(v), rule = 2)
  peak_f <- ln(peak); threshold <- exp(peak_f(log(0.30)))
  spread <- 1 + (z / Z0)^2
  # Channel area (mm^2) where a particle of size i gives at least power p (max along its path, x = 0)
  area_over <- function(i, p) {
    r <- G[i, ] / spread / p
    sum(2 * ifelse(r > 1, W0 * sqrt(spread) * sqrt(0.5 * log(pmax(r, 1))), 0)) * dz
  }
  # Apparent size: the smallest diameter whose focal-point power reaches the observed power
  mono <- cummax(peak); keep <- !duplicated(mono)
  power_at <- function(d) exp(approx(log(D[keep]), log(mono[keep]), log(d), rule = 2)$y)
  s_edges <- exp(seq(log(0.30), log(10), length.out = 90)); s_mid <- sqrt(s_edges[-1] * s_edges[-90])
  p_edges <- power_at(s_edges)
  A <- t(vapply(seq_along(D), function(i) vapply(p_edges, function(p) area_over(i, p), 0), s_edges))
  detected <- vapply(seq_along(D), function(i) area_over(i, threshold), 0)
  half <- vapply(seq_along(D), function(i) area_over(i, max(0.5 * peak[i], threshold)), 0)
  app <- A[, -90] - A[, -1]; app[, 89] <- app[, 89] + A[, 90]      # area by apparent size
  in25 <- s_mid < 2.5
  mass <- as.vector(app[, in25] %*% s_mid[in25]^3) / D^3
  kept <- ifelse(detected > 0, mass / detected, NA)
  kept[D <= 0.305] <- 1                                  # at the threshold, seen only at true size
  psize <- ifelse(detected > 0, half / detected, 0)
  lin <- function(v) function(d) approx(log(D), v, log(d), rule = 2)$y
  list(D = D, peak = peak, q_sca = Q, area_by_size = app, s_mid = s_mid,
       peak_power = function(d) exp(peak_f(log(d))),
       detected_fraction = lin(detected / CHANNEL_AREA), sized_fraction = lin(psize),
       scattering = lin(1.5 * Q / D), efficiency = lin(1.5 * Q / D * psize),
       apparent_mass = lin(pmin(kept, 1)), pulse_mass = lin(mass / max(mass)),
       apportion = function(d, br = c(.3, .5, 1, 2.5, 5, Inf)) {
         r <- app[which.min(abs(D - d)), ]; tapply(r, cut(s_mid, br), sum) / sum(r) })
}

# Published sizing efficiency, three ways
eff_eq16   <- function(d) pmin(1, exp(-3.22 * log10(d / 0.30)))       # capped at 1 below 0.30 um
eff_table1 <- function(d) exp(approx(log(c(.3, .4, .7, 1, 2, 10)),    # 50%-of-peak column
                                     log(c(1, .724, .340, .135, .047, .010)), log(d), rule = 2)$y)
# Detection of small particles: their Fig. 7 caption (50% at 0.30, 1% at 0.20 um) and, separately,
# the roll-off actually drawn in Fig. 5 (read off the page: dashed line / solid line)
det_fig7 <- function(d) 1 / (1 + (d / 0.30)^(-log(99) / log(1.5)))
det_fig5 <- function(d) approx(c(.20, .22, .24, .25, .26, .28, .30), c(.01, .08, .30, .48, .70, .90, 1),
                               d, yleft = 0, yright = 1)$y
FIG5 <- data.frame(D = c(.25, .30, .35, .40, .50, .60, .70, .80, .90, 1, 1.2, 1.5, 2),   # m2/g, read off
                   pms = c(.69, 1.88, 2.32, 2.67, 2.29, 2.05, 1.50, 1.10, .83, .48, .25, .07, .06))
