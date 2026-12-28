# Effective small-particle response: analysis plan

Written 26 December 2026, before any midpoint other than the existing curve was scored in this analysis. Exploratory: the ASCENT, Manchester, London and Table Mountain results for "Figure 5" and "no attenuation" were already known, and a coarse search at Table Mountain had already favored midpoints of 0.15-0.19 um.

**Question.** At what particle diameter does the effective PMS5003 response fall by half, how well can ambient data tell, and does one value work at every site? The quantity is an *effective small-particle response*. It combines detection, sizing, particle growth and the manufacturer's algorithm, and is not a detection efficiency.

## Signal
Signal = sum over size bins of N(D) x Csca(D, m, 657 nm) x S(D) x P. S is the sizing efficiency from Table 1 of Ouimette et al. (2024), 1 below 0.30 um. Index 1.52+0.002i. Only P changes.
- **A** Figure 5-informed P (existing curve). **B** P = 1 (no additional attenuation).
- **C, Model 1** P = 1/(1+exp(-(D-D50)/w)), D50 = 0.15 to 0.32 um in steps of 0.005, w = 0.01 um. Sensitivity: w = 0.005, 0.02, 0.04.
- **D, Model 2** P = 1/(1+exp(-(ln Q - ln Q50)/sigma)), Q = Csca as a proxy for the light collected. Q50 is given as the diameter of a 1.52+0.002i particle with that Csca, on the same grid. sigma = w x dlnCsca/dD at that diameter, so that both models have the same steepness there.
  With one index and no growth D equals C apart from a small difference in curve shape. They are compared with growth (index diluted with water), and on days with composition (index from daily species).
- Model 3 (laser beam) and Model 4 (free shape) are not run now.
- Each with and without particle growth: kappa-Koehler growth at the laser, outdoor air + 4.8 C with the dew point kept, water activity capped at 0.95. Kappa: London 0.265, Manchester 0.267, ASCENT station medians from composition, Table Mountain 0.27 (assumed).

## Data (daily means, at least 18 hours, bins 0.0166-0.604 um everywhere)
| Site | Sizes | Weather |
|---|---|---|
| London 2020-21 | SMPS (dried) | the one sound PurpleAir sensor; outdoor temperature = housing - 2.7 C |
| Manchester, three periods (to 31 Aug 2020; to 23 Aug 2021; after) | SMPS | outdoor |
| Rubidoux, Look Rock, South DeKalb (ASCENT) | SMPS, days of the size and composition analysis | outdoor regulatory monitor, so the failed PurpleAir humidity sensors are not used |
| Table Mountain 2020 | DMPS, days with scattering of at least 5 Mm-1 | outdoor; no reference PM2.5 needed |
Sensitivity: Manchester FIDAS sizes converted to index 1.52 (0.18 um and above only, so it cannot see lower midpoints well); ASCENT and Table Mountain to 0.8 um; all ASCENT size days.
JPL SEMS is left out: 78 days in 13 weeks, already used for a particle-count test.

## Scoring
ln(PurpleAir PM2.5) = a + b ln(signal) + RH + RH2 + temperature. Each calendar month predicted from the others. RMSE and R2. Intervals: 5,000 resamples of weeks. Sensitivity: b fixed at 1.
1. **Curve** RMSE against D50 for each site, with and without growth.
2. **Range not distinguishable from the best**: every D50 whose RMSE minus the best RMSE has a 95% interval that includes zero or lies below it. **Upper bound**: the largest D50 in that range. No bound is claimed if the range reaches 0.32. A lower bound is claimed only if the range stops above 0.15; an estimate of 0.15 means "0.15 or lower".
3. **Estimated midpoint scored fairly**: D50 chosen by the same month-by-month scoring inside the training months only, then compared with A and B on the excluded month.
4. **Between sites**: D50 chosen in London and used unchanged elsewhere; and chosen from all sites but one (mean over places of RMSE divided by the RMSE without attenuation; Manchester's periods count as one place) and used at the one left out. The regression coefficients are fitted locally, so this tests the midpoint, not the whole equation.

## Recovery test
At each site: real days, sizes and weather. A sensor with a known midpoint (0.15, 0.20, 0.25, 0.30 um, or no attenuation) is simulated from the fitted relationship; noise = the site's own residuals with the sign flipped at random by week, which keeps their size and persistence. 500 repeats. Fitted with Model 1, w = 0.01.
| Case | True sensor and particles | Analyst assumes |
|---|---|---|
| noise only | growth at laser RH | the same |
| sizes 10% low | true diameters 1.1 x measured | measured |
| sizes 10% high | true diameters 0.9 x measured | measured |
| growth ignored | growth | no growth |
| growth too small | kappa x 1.5 and laser +3.2 C | kappa, +4.8 C |
| growth too large | no growth | growth |
| both | sizes 10% low and growth | measured, no growth |
| fixed growth 1.05, 1.11, 1.18, 1.25 | every particle larger by this factor in the sensor than when sized (true midpoint 0.25 um only) | no growth |

Three diameters are kept apart: the true dry one, the one the sizing instrument reports (true / 1.1 or true / 0.9 in the size-error cases) and the one inside the PurpleAir (true x growth). The midpoint of the simulated sensor applies to the last. The fixed-growth rows were added at the lead author's request before the simulation was run, after the curves of step 2 had been seen.

Reported: median and 95% range of the estimate; share within 0.02 um; how often the upper bound falls below the true value; and **how often a true 0.25 um sensor is estimated at 0.20 um or lower**.

**ADDED after the first run of the recovery test:** (a) the case "sizes 10% low and growth too small", analyst models growth, because the first run combined the two errors only for an analyst who ignores growth; (b) the same errors applied at every site at once and one midpoint estimated from all places together, as in step 2; (c) the share of the unattenuated signal that comes from particles below 0.15, 0.20, 0.25 and 0.30 um.

## Reading the result
Common midpoint near 0.22: response extends below our reading of Figure 5. Near 0.25 only after growth: growth reconciles them. Model 2 transfers better: composition or water matters. Different midpoint per site: sampling or instruments differ. B always as good: Mie scattering alone is enough. Wide range: an upper bound at most. Anything added after seeing results is labelled ADDED.

**ADDED after the main results:** (d) the all-places estimate repeated for every sensitivity version, plus one version with diameters x 1.1, kappa x 1.5 and laser +3.2 C together; (e) step 6, Model 1 on the 518 ASCENT station-days of the paper, with outdoor weather and with the corrected humidity and temperature inside the housing.

---

# Changes made on 27 December 2026, after all results were known

- **Midpoints** now run from 0.05 to 0.32 um, not from 0.15. The lowest value tested before, 0.15 um, was the best or inside the range at several sites, so the lower end of the range could not be read. An estimate of 0.05 means "0.05 or lower", which is close to no attenuation.
- **Intervals** come in two kinds, from the same 2,000 resamples of weeks (5,000 before). `refit_lo` and `refit_hi`: all models fitted again in every resample; the paper uses these. `fixed_lo` and `fixed_hi`: predictions of the excluded months kept, as planned below; they are narrower. A midpoint chosen earlier (points 3 and 4 of the scoring) is kept in the resamples. In the simulations the bounds still keep the predictions fixed.

---

# Second round, written 27 December 2026 before anything in it was scored

Exploratory. Known beforehand: everything in `results/` above, and the number of hours, days and weeks in each humidity and composition category (counted before this plan to see what is feasible). No error, gain or midpoint by category had been calculated.

## 7. Dry and weakly hygroscopic conditions
**Question.** If growth between the sizing instrument and the laser were the whole explanation, the Figure 5 curve should be adequate when particles hardly grow. Does weaker attenuation still predict better then?

**Unit.** Hours, because daily means below 30% RH exist only at Rubidoux (34 days) and Table Mountain (104). Same hours as the days of step 2. Outcome ln(PurpleAir PM2.5); hours with PurpleAir below 0.5 ug/m3 are left out, since the logarithm there is mostly noise (sensitivity: all hours above zero). Dependence between hours: calendar months are left out whole, and intervals resample whole weeks. Check: means over the hours of a day that fall in the category (at least 3 hours).

**RH at the laser** = outdoor dew point at outdoor temperature + 4.8 C. ASCENT and Manchester use outdoor monitors and London the one sound sensor, so no failed humidity sensor enters. Categories: below 30, 30-50, 50-70, above 70%.
**Hygroscopicity** kappa from daily composition (organics 0.15, ammonium sulfate 0.5, ammonium nitrate 0.6, black carbon 0): below 0.25 and 0.25 or more. Not available at Table Mountain, which enters the humidity categories only. The daily kappa is applied to each hour of the day.

**Scores within each category and site** (ln signal, RH and temperature refitted in the category): RMSE without attenuation minus RMSE with Figure 5, both on dry diameters as reported, and the error curve over midpoints. Averages over places as in step 2 (relative errors; Manchester's periods share one weight).
A category is reported with an interval only with at least 10 weeks, 3 months and 100 hours at that site. Smaller ones are listed and not interpreted.

**Continuous version.** ln(PurpleAir) = a + b ln(A) + c x + d RH + e RH2 + f T + g kappa + interactions of ln(A) and x with RH and with kappa, and of x with RH x kappa; x = ln(signal without attenuation) - ln(signal with Figure 5). c/b = 0 means Figure 5 is right, c/b = 1 means no attenuation is right: the "share of the attenuation that the data remove". Evaluated at RH 25, 40, 60 and 75% and at kappa 0.20 and 0.35. Site by site, then averaged over places.

**What each explanation predicts.** Simulated sensors on the same hours, with the site's own residuals (sign flipped by week): (i) Figure 5 response with growth at the laser; (ii) Figure 5 response, true diameters 10% larger than reported, no growth; (iii) no attenuation, no growth. 200 repeats each, scored like the observations. A result is read against these, because x varies less in some categories than in others.

**Similar aerosol in dry and humid hours.** Hours below 40% and above 60% RH are matched within site on fifths of ln(signal without attenuation) and fifths of x (25 cells); each cell gets the same total weight in both groups. The gain is then compared.

**Reading, fixed now**
| Result | Meaning |
|---|---|
| Gain near zero in dry hours, larger in humid ones | Growth is a sufficient explanation |
| Gain clearly present in dry hours of low kappa, similar to humid hours | Growth alone is not enough. Does NOT separate sizing error from sensor response: both predict this |
| Gain or c/b rises with kappa at the same RH | Growth contributes |
| Dry-hour gain compatible with (i) | The dry hours cannot decide |
A sizing sample that was not dried (possible at Manchester and Table Mountain, unknown at ASCENT) makes reported sizes in dry hours the least affected, so it does not create a gain there.

## 8. Recovery test: refractive index and combined realistic errors
Same method as step 3, all places together, and single sites. The analyst always assumes index 1.52 + 0.002i, reported sizes, main growth.
- **E, wrong index.** Real part of the true dry index from daily composition. Representative values for secondary organic aerosol at 532 nm are 1.44 (biogenic) to 1.55 (anthropogenic) (Kim and Paulson 2013), and individual values reach about 1.6; with ammonium sulfate 1.53, ammonium nitrate 1.55 and black carbon 1.85 + 0.71i the site medians span about 1.48 to 1.61, imaginary part 0 to 0.07. Cases: 1.48 + 0i; 1.60 + 0i; 1.60 + 0.07i; and the daily composition index (organics 1.50). The sensor threshold is (a) in diameter and (b) in scattered light, equal to the stated midpoint for index 1.52 + 0.002i, so that a lower index moves the diameter threshold up.
- **F, G, H, combined realistic errors** for true midpoints 0.25, 0.20 and none. Each repeat draws: true/reported diameter for each place; kappa multiplier 0.7-1.5; laser temperature rise 3.2-4.8 C; index 1.48-1.60, imaginary 0-0.07 (all uniform; index, kappa multiplier and temperature shared by all places). Diameter errors in two versions: **justified**, true/reported uniform 0.97-1.03 independently at London, Manchester and Table Mountain, and 0.90-1.03 at the ASCENT stations (one draw, same instruments); **wide**, uniform 0.90-1.10, one draw for all places, the worst case. 40 draws of errors x 12-13 draws of noise = 500 repeats.
- Reported: how often a true 0.25 um sensor is estimated at 0.20 um or lower, and as low as observed (0.18).

## 9. One response at independent sites, nothing refitted
Midpoint, intercept and slope of ln(PurpleAir) on ln(signal) are fitted at the development sites and applied unchanged. Splits: ASCENT to London; London to ASCENT; ASCENT + London to Table Mountain and to Manchester (each period). With growth modeled, main version without RH and temperature terms (they are known to transfer badly); with them as a second version. Development sites have equal weight. The midpoint is chosen by leaving out months with a separate intercept for each development site, so that differences in instrument level do not choose it; the final equation has one intercept.
Compared with Figure 5 and with no attenuation, fitted the same way: RMSE unchanged; mean error (level); RMSE after the level is removed at the new site. Intervals: weeks resampled at development and test sites and coefficients refitted, midpoint held.
**Reading.** A common response is supported only if the fitted midpoint beats BOTH Figure 5 and no attenuation at independent sites. If it only beats Figure 5, the finding remains "weaker attenuation".

## 10. Diameter errors that can be justified without PurpleAir data
A list, no new analysis.

**Added to section 8 and 9 before they were run, after section 7 had been seen:** in the combined-error draws the threshold is in diameter or in scattered light with equal chance; the share of repeats in which the all-places upper bound falls below the true midpoint is also reported (200 repeats); in the version with weather terms, section 9 uses outdoor RH and temperature at every site so that the terms mean the same everywhere.

## 11. Final recovery simulation: diameter errors specific to each instrument
Written 27 December 2026 after a further request at 02:03 UTC. By then sections 7 to 9 had been run, including the first combined-error cases of section 8 (true 0.25 um estimated at 0.20 or lower in 0.2% with "justified" and 3% with "wide" errors). The cases below replace those two; both stay in the results. The reading of the dry-hour analysis asked for in that message is the same as the table in section 7, fixed before scoring; London is now reported first, then ASCENT.

c = true dry diameter / reported diameter. c above 1 (sizes read too small) is the direction that makes a 0.25 um sensor look like a smaller one. PurpleAir data play no part in these ranges. All draws are uniform.
| Instrument | Range of c | Source |
|---|---|---|
| London SMPS | (0.97 to 1.03) x (0.95 to 1) | 3% is the pass limit for 203 nm latex spheres in the calibration procedure of the European networks (Wiedensohler et al. 2018); we have no latex record for this instrument. Second factor: the sample is dried (Nafion), RH after drying not reported; at 40% RH and kappa 0.265 particles are still 5% larger than dry |
| ASCENT SMPS (3, one draw) | 0.90 to 1.03 | Yang et al. (2026, preprint): standard processing gives diameters 7 to 11.5% too large at a sister station with the same instrument model, which would give c = 0.90 to 0.93. Whether it applies here is unknown, so the range runs to the +3% limit |
| Manchester SMPS (3 periods, one draw) | 0.94 to 1.03 | Factory certificate: 103.0 nm for 100 nm spheres (c = 0.97), with 3% either side, widened to +3%. The certificate covers 6 to 221 nm only and dates from 2018, before the count level changed |
| Table Mountain DMPS | range that brings calculated scattering at 550 nm into agreement with the nephelometer in the best and worst month (calculated in the script, no PurpleAir) | Ouimette et al. (2022) data |
Not checked independently: Manchester above 0.22 um, which is where the threshold lies. The FIDAS comparison cannot settle it, because the counts of the two instruments changed relative to each other. So a second version uses a stated range of 0.90 to 1.10 at Manchester.
A sample that is not dried makes reported diameters too large, so c falls below 1. This may apply at Manchester, Table Mountain and ASCENT and is not added; it acts against the finding we are testing.

**Cases** (each with growth, index and threshold type drawn as in section 8; 500 repeats): (1) instrument-specific ranges; (2) the same with 0.90 to 1.10 at Manchester; (3) every instrument at the upper end of its range; (4) c = 1.00, 1.03, 1.05, 1.08, 1.10 and 1.15 at all places at once, to show how large a common error is needed. True midpoints 0.25, 0.20 and none.
**Reported:** estimate at 0.20 um or lower and at 0.18 um or lower, for each site and all places together.
**ADDED to section 7 after its results:** the gain expected from a Figure 5 sensor when sizes read 10% low and growth is larger than assumed (kappa x 1.5, +3.2 C), since that combination was the strongest alternative in step 3; and intervals for the expected shares.
