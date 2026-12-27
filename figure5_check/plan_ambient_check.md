# Does a closer copy of the published response change the ambient results?
Written 24 December 2026, before any ambient result was calculated.

Response compared: T_fit(D) = [c + (1-c) exp(-k (D-0.30))] / [1 + (D/D50)^(-n)], with the exponential part equal to 1 below 0.30 um,
D50 = 0.24968 um, n = 22.158, k = 3.1038 per um, c = 0.03893. Fitted only to the published curve of Ouimette et al. (2024),
Figure S54 (RH 21%), over 0.205 to 2.2 um. No PurpleAir or ambient data were used, and it will not be adjusted to them.
Above 2.2 um use the Table 1 interpolation (difference at the join is small and few data are there).

Everything else is as in the paper: Mie at 0.657 um, 1.52+0.002i, the same hours, monitors, models and bootstrap.
Compare T_fit with the primary response (Table 1 x Figure 5 factors) and with Equation 16:
1. ASCENT, 3 primary stations and Denver La Casa: correlation of daily ln R; R2 of the PurpleAir/reference ratio on ln R; paired difference in R2 with 95% interval (weeks resampled).
2. The same stations: gain of the optical response in the calibration/adjusted model (meteorology and reference PM2.5 held), if the existing script gives it without a full re-run.
3. JPL, 122 filter days: R2 with all sizes and cut at 0.81 um.
Rule: the primary model stays as it is if every main R2 changes by less than 0.02 and no conclusion changes. Otherwise report it and let the lead author decide.
