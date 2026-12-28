# Does a better optical response give a better calibration? Analysis plan

Written 27 December 2026 (02:30 UTC), before any calibration or bias model with particle growth or with an estimated attenuation midpoint was scored. Exploratory.

**Already known when this was written.** For the Figure 5-informed response and for no additional attenuation: prediction of PurpleAir readings at every site, the size-augmented model (M2) for bias and calibration in London, Manchester and at the ASCENT stations, and the transfers. For growth: prediction of PurpleAir readings only (two-by-two tables). For the midpoint: the ranges estimated from PurpleAir readings (about 0.18 um with growth). Not known: how bias, local calibration or transferred calibration change with growth or with an estimated midpoint.

## Question
Removing the additional attenuation below 0.30 um, and modeling growth, improve the prediction of PurpleAir readings. Does that improvement carry over to (a) explaining measurement bias, (b) local calibration, (c) transferred calibration?

## Optical versions (rows)
Signal = sum over bins of N(D) x Csca(D, m, 657 nm) x S(D) x P(D), index 1.52 + 0.002i, mobility diameters 0.0166 to 0.604 um at every site. S is the sizing efficiency (1 below 0.30 um). Only P and the diameter used change.
| Row | P below 0.30 um | Diameter |
|---|---|---|
| M1 | no optical term | |
| A. Figure 5-informed | our implementation of Figure 5 | as reported |
| B. No additional attenuation | 1 | as reported |
| C. Growth | Figure 5 | grown to the humidity at the laser |
| D. Growth, no additional attenuation | 1 | grown |
| E. Estimated attenuation | logistic in diameter, width 0.01 um, midpoint 0.15 to 0.32 um in steps of 0.005, or no attenuation | grown |
| E0 (sensitivity) | as E | as reported |
Growth: kappa-Koehler, humidity at the laser from the PurpleAir housing humidity and temperature (checked sensors only), air at the laser 4.8 C warmer than outdoors and the housing 2.7 C warmer, water activity capped at 0.95, index diluted with water. Kappa: London 0.265, Manchester 0.267, ASCENT station medians from composition. E is the main estimated row because a sensor threshold applies to the particle as it is inside the sensor.

**Midpoint (rows E, E0).** Chosen from training data only, by the fit to PurpleAir readings and never by the reference: ln(PurpleAir) = a + b ln(signal) + RH + RH2 + temperature, smallest residual sum of squares over the 35 midpoints and "no attenuation" (all have the same number of coefficients). Local tests: chosen again for every excluded month from the other months. Transfer: chosen at the training sites only (for several stations, the mean over stations of the residual sum of squares relative to no attenuation, each station fitted by itself). The choice is repeated inside every resample.

## Columns
1. **Prediction of PurpleAir readings**: R2 of ln(PurpleAir) from ln(signal) + RH + RH2 + temperature, calendar months excluded in turn. M1 row: weather alone.
2. **Bias explained**: R2 of ln(PurpleAir/reference) from ln(reference) + RH + RH2 + temperature + ln(R), months excluded. R = signal divided by the reported volume in the same bins (the response per unit volume of M2).
3. **Local calibration MAE**: ln(reference) from ln(PurpleAir) + RH + RH2 + temperature + ln(R), months excluded, error in ug/m3.
4. **Transferred calibration MAE**: the same model fitted elsewhere and applied unchanged: each ASCENT station from the other two; the three ASCENT stations to London and to Manchester (stations weighted equally); Manchester to London and back.
Composition is not added, so that only the optical version changes.

## Days and validation
The days of Table 6 of version 5.4: London 417, Manchester 441 (PurpleAir housing weather, sound sensors only; composition available, at least 18 hours, PurpleAir and reference at least 1 ug/m3). ASCENT: the corrected humidity. Hourly size bins are at hand for 518 of the 533 station-days of Table 6 (12 at Look Rock and 3 at Rubidoux are missing from the hourly table), so every ASCENT row uses the 518. All four columns use the same days at a site. Differences from Table 6 to be expected and reported: 518 instead of 533 ASCENT days; the common size range instead of sizes to 0.8 um at ASCENT; column 1 on the calibration days instead of the 484 London days of Table 4.
**Check before anything else is read:** row A must reproduce M2 in `london_composition_models.csv` and `london_transfer.csv` exactly for London and Manchester, and M1 and M2 from `ascent_tables/ascent_daily.csv` on the 518 days.

## Uncertainty
2,000 resamples of whole weeks; in each one every model is refitted and the midpoint chosen again. Transfer: weeks resampled at training and test sites. ASCENT mean: equally weighted mean of the three stations, resampled independently. Reported for each site, the ASCENT mean, and each transfer: the change from M1 and the change from row A, with 95% intervals. A change is called clear only if its interval excludes zero.

## Reading, fixed now
| Outcome | Meaning |
|---|---|
| B, D or E predict PurpleAir readings better than A, but bias R2 and calibration MAE do not change clearly | Understanding the sensor better does not by itself improve PM2.5 estimates: the calibration's own terms already absorb what the response adds. This is the result the earlier work points to |
| Bias R2 rises with the better versions but MAE does not fall | The response describes the monitor's error, but ln(PurpleAir) and weather already carry that information for predicting the reference |
| Local MAE falls clearly with the better versions | The Figure 5 curve was holding back the size-augmented calibration; the earlier "limited improvement" was partly a consequence of the response used |
| Transferred MAE falls although local MAE does not | A better response matters where the calibration cannot adapt locally |
| Transferred MAE rises with E | The estimated midpoint does not carry between sites, or instruments size differently |
| Versions differ in direction between sites | No general statement; report by site |
The UK reference is a FIDAS, whose own error may depend on size, and a calibration can only be as good as its reference. Growth is modeled, not measured. A null result says nothing about a laboratory-measured response.

Anything added after results are seen is labelled ADDED.

**ADDED 27 December 2026, after the results were known:** (a) the midpoints of row E now run from 0.05 um, not 0.15 um; (b) the daily averages of PurpleAir and the reference use only the hours that have particle sizes, at every site. The days are unchanged. Neither change moved any interval to or from zero.
