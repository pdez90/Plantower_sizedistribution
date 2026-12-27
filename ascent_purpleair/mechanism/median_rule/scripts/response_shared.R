# response_shared.R: ONE shared PMS5003 response function; versions that differ only in what happens to small particles
#
#   source("./ascent_purpleair/mechanism/median_rule/scripts/response_shared.R")
#   response_shared(c(0.2, 0.5, 1.5), "fig5")        # diameters in um (volume-equivalent); response per unit particle volume, um^-1
#   response_shared(D, "fig5", m = 1.51 + 0i) / 1.7   # mass scattering efficiency, m2/g, for density 1.7 g/cm3 (Figure 5 of the paper)
#
# response = Mie total scattering at 0.657 um x sizing (Table 1, 50% of peak power) x detection / volume (Ouimette et al. 2024)
#   "fig5"  detection read off Figure 5 (PMS5003 line / ideal line): 1 at 0.30, about 0.5 at 0.25, 0 below 0.20 um. Identical to V3
#   "fig7"  logistic, 50% at 0.30 and 1% at 0.20 um (Figure 7 caption; Plantower's figure, not a measurement)
#   "none"  no detection loss. Upper limit
#   "fig7_published"  the smaller of the fig7 detection and the sizing at each diameter, as Figure 7 is drawn (detection, then sizing; not multiplied)
# Never multiply two detection terms. Sizing: 1 at and below 0.30 um; between 0.30 and 0.40 um, where Table 1 has no value, a straight line in
# log-log from 1 to 0.724 (0.35 um: 0.841); log-log between the published points up to 10 um; constant above.
source("./ascent_purpleair/mechanism/median_rule/scripts/response_curves.R")
detection_shared <- function(D, version = c("fig5","fig7","none")) { version <- match.arg(version); switch(version, fig5 = rc_fig5(D), fig7 = 1 / (1 + exp(-45.95 * (D - 0.30))), none = rep(1, length(D))) }
efficiency_shared <- function(D, version = c("fig5","fig7","none","fig7_published")) { version <- match.arg(version)      # sizing and detection together
  if (version == "fig7_published") pmin(rc_table1(D), detection_shared(D, "fig7")) else rc_table1(D) * detection_shared(D, version) }
response_shared <- function(D, version = c("fig5","fig7","none","fig7_published"), m = RC_INDEX) {
  version <- match.arg(version); stopifnot(is.numeric(D), all(D > 0))
  vapply(D, function(d) rc_q_sca(pi * d / RC_LAMBDA, m) * pi / 4 * d^2, 0) * efficiency_shared(D, version) / (pi / 6 * D^3)
}
