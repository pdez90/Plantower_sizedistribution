# Convert GRIMM optical diameters (sizes of polystyrene spheres that scatter the same light) to the
# diameters of spheres with an ambient refractive index. Base R; needs mie() from pms5003_response.R.
#
# Optics: 655 nm (Grimm 1.109 manual), light collected by two facing parabolic mirrors, 30 to 150 and
# 81 to 98 degrees, centred on 90 degrees; calibration with polystyrene latex, 1.59 + 0i
# (https://doi.org/10.5194/ar-4-429-2026, after Heim et al. 2008). These describe the 1.109. The EDM 164
# brochure gives 660 nm and the same 0.25 to 32 um channels, but not its angles, so its optical cell is
# assumed to be the same. Total scattering and the Plantower's geometry are not used.
#
# Weights: "paper" (default) counts light at 81 to 98 degrees twice and the rest of 30 to 150 degrees once,
# as that paper specifies. "cone" was the default until 23 December 2026: it weights each angle by the share
# of directions around the beam that the two mirrors cover, which gives 81 to 98 degrees at most 1.15
# times the weight of its surroundings. It is kept to show how little the choice matters below 0.65 um
# (under 2% for 1.52+0.002i, up to 4% for 1.45+0.001i).

# Share of directions at scattering angle t that fall in a cone of half-angle h about the 90 degree axis
cone <- function(t, h) { z <- cos(h) / pmax(sin(t), 1e-9); ifelse(z < 1, acos(pmin(z, 1)) / pi, 0) }

grimm_signal <- function(D, m, lambda = 0.655, geometry = "paper") {
  t <- seq(30, 150, 0.25) * pi / 180
  w <- if (geometry == "cone") cone(t, 60 * pi / 180) + cone(t, 9 * pi / 180) else
    1 + (t >= 81 * pi / 180 & t <= 98 * pi / 180)     # double weight between 81 and 98 degrees
  vapply(D, function(d) { s <- mie(d * LAMBDA_UM / lambda, m, cos(t))  # mie() works at LAMBDA_UM
    sum((s$s1 + s$s2) * sin(t) * w) }, 0)
}

# Response curves are smoothed and forced to rise, as an instrument's calibration curve must
grimm_curve <- function(m, D = exp(seq(log(0.15), log(6), length.out = 500)), smooth = 0.06, ...) {
  y <- log(grimm_signal(D, m, ...)); x <- log(D)
  y <- vapply(x, function(a) { k <- dnorm(x, a, smooth); sum(k * y) / sum(k) }, 0)
  up <- cummax(y); down <- rev(cummin(rev(y))); y <- (up + down) / 2 + seq_along(y) * 1e-9
  list(x = x, y = y)
}
grimm_convert <- function(D_reported, m, m_cal = complex(real = 1.59, imaginary = 0), ...) {
  a <- grimm_curve(m_cal, ...); b <- grimm_curve(m, ...)
  exp(approx(b$y, b$x, approx(a$x, a$y, log(D_reported))$y, rule = 1)$y)
}
