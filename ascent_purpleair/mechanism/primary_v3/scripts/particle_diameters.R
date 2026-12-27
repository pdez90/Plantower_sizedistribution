# particle_diameters.R (K2): mobility, volume-equivalent and aerodynamic diameters, in um. Base R only, reads no files.
#   ve_from_mobility(dm, shape)            volume-equivalent diameter from mobility:   dve/Cc(dve) = dm / (shape x Cc(dm))
#   aero_from_ve(dve, density, shape)      aerodynamic diameter:                       da^2 Cc(da) = dve^2 Cc(dve) x density / shape   (density relative to 1 g/cm3)
#   ve_from_aero(da, density, shape)       the reverse, for a cutoff such as aerodynamic 2.5 um
# Cc: Cunningham slip correction, mean free path 0.066 um (about 20 C, 1 atm; ambient station pressure is not used). shape = dynamic shape factor, 1 for a sphere.
slip_cc <- function(d, mfp = 0.066) 1 + 2 * mfp / d * (1.257 + 0.4 * exp(-0.55 * d / mfp))       # Allen and Raabe form, as in Hinds
pd_solve <- function(f, y) vapply(y, function(v) exp(uniroot(function(l) f(exp(l)) - v, log(c(1e-4, 100)), tol = 1e-12)$root), 0)
ve_from_mobility <- function(dm, shape = 1) if (shape == 1) dm else pd_solve(function(d) d / slip_cc(d), dm / (shape * slip_cc(dm)))
aero_from_ve <- function(dve, density, shape = 1) pd_solve(function(d) d^2 * slip_cc(d), dve^2 * slip_cc(dve) * density / shape)
ve_from_aero <- function(da, density, shape = 1) pd_solve(function(d) d^2 * slip_cc(d), da^2 * slip_cc(da) * shape / density)
