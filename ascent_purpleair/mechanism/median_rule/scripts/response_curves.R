# response_curves.R: predicted PMS5003 response by particle diameter (Ouimette et al. 2024), four versions. Base R only, reads no files.
#
#   source("./ascent_purpleair/mechanism/median_rule/scripts/response_curves.R")
#   response_curve(c(0.2, 0.5, 1.5), "V3")          # diameters in um; returns response per unit particle volume, um^-1
#   Response of a size distribution N (number per bin at diameters D):
#     sum(N * D^3 * response_curve(D, "V3")) / sum(N * D^3)
#
# response = total Mie scattering cross-section at 0.657 um (m = 1.52 + 0.002i) x fraction sized correctly x fraction detected / (pi/6 D^3)
# No density, and no extra loss from light that misses the detector. To use mass, divide by density.
#   V1  Eq. 16 capped at 1, no roll-off           V2  Eq. 16, Figure 5 roll-off below 0.30 um
#   V3  Table 1 sizing, Figure 5 roll-off (main)  V4  Eq. 16, Figure 7 detection limit
# The reported ASCENT results use 0.013 to 0.81 um only. Above that the same formulas are applied unchanged. Table 1 ends at 10 um; V3 is held constant in efficiency beyond it.
RC_LAMBDA <- 0.657; RC_INDEX <- complex(real = 1.52, imaginary = 0.002)
rc_q_sca <- function(x, m) {              # Mie scattering efficiency of a sphere, size parameter x
  n_max <- as.integer(x + 4 * x^(1/3) + 2); mx <- m * x; n_down <- as.integer(max(n_max, Mod(mx)) + 16)
  D <- complex(n_down + 1); for (n in n_down:1) D[n] <- n / mx - 1 / (D[n + 1] + n / mx)
  p0 <- cos(x); p1 <- sin(x); c0 <- -sin(x); c1 <- cos(x); s <- 0
  for (n in seq_len(n_max)) {
    p <- (2 * n - 1) * p1 / x - p0; cc <- (2 * n - 1) * c1 / x - c0
    xi <- complex(real = p, imaginary = -cc); xi1 <- complex(real = p1, imaginary = -c1)
    ta <- D[n + 1] / m + n / x; tb <- D[n + 1] * m + n / x
    a <- (ta * p - p1) / (ta * xi - xi1); b <- (tb * p - p1) / (tb * xi - xi1)
    s <- s + (2 * n + 1) * (Mod(a)^2 + Mod(b)^2); p0 <- p1; p1 <- p; c0 <- c1; c1 <- cc
  }
  2 * s / x^2
}
rc_eq16   <- function(D) pmin(1, exp(-3.22 * log10(D / 0.30)))
rc_table1 <- function(D) exp(approx(log(c(.01,.30,.40,.70,1,2,10)), log(c(1,1,.724,.340,.135,.047,.010)), log(D), rule = 2)$y)
rc_fig5   <- function(D) approx(c(.20,.22,.24,.25,.26,.28,.30), c(.01,.08,.30,.48,.70,.90,1), D, yleft = 0, yright = 1)$y
rc_fig7   <- function(D) 1 / (1 + (D / 0.30)^(-log(99) / log(1.5)))
response_curve <- function(D, version = c("V3","V1","V2","V4"), m = RC_INDEX) {
  version <- match.arg(version); stopifnot(is.numeric(D), all(D > 0))
  f <- switch(version, V1 = rc_eq16(D), V2 = rc_eq16(D) * rc_fig5(D), V3 = rc_table1(D) * rc_fig5(D), V4 = rc_eq16(D) * rc_fig7(D))
  vapply(D, function(d) rc_q_sca(pi * d / RC_LAMBDA, m) * pi / 4 * d^2, 0) * f / (pi / 6 * D^3)
}
