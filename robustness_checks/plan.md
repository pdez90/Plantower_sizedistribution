# Plan of the exploratory checks (Section S21)

Written 29 December 2026, before any of these checks was scored. All of them are exploratory: the main results were already known. Existing data only. Nothing here changes another script, table or seed. Inputs are the results of the earlier stages. The daily PurpleAir values stay in `local_only/`, which is not in the repository.

Common rules: models M1 to M4, terms, days and equal station weights as in the paper. Intervals are 95%, from 2,000 resamples of whole weeks (Monday to Sunday) within each site, all models refitted in every resample, differences paired. Seed 20261229 everywhere. Before anything new is scored, the script must reproduce the published point estimates to 1e-6.

## A. How far each excluded station lies outside the training data
Five-station transfer (1,176 station-days, M1 and M3), each station left out in turn. "Outside" is defined on the training stations only, without looking at errors:
1. Main: Mahalanobis distance in the five things M3 uses (ln PurpleAir, RH, temperature, sulfate fraction, nitrate fraction), mean and covariance of the training days with equal station weights. Outside = beyond the distance that holds 95% of the (equally weighted) training days.
2. The same with ln reference PM2.5 in place of ln PurpleAir.
3. Sulfate and nitrate fractions only.
4. Nearest-neighbour check: distance to the nearest training day in standardized units; outside = beyond the 95th percentile of the distance from a training day to the nearest day at another training station.
5. Separate ranges: outside the 2.5 to 97.5% range of the training days in at least one variable.
Reported: share of days outside, MAE of M1 and M3 and the change, inside and outside. A group with fewer than 20 days is shown but not interpreted. Status of a day (in or out) is kept fixed in the resamples.
Reading: if composition raises the error at Rubidoux only outside, the deterioration is mainly extrapolation. If it also does so inside, the relationship differs under similar conditions. This cannot separate reference or composition measurement differences.

## B. Signed error, RMSE, error by level, agreement in the average
Months excluded: three ASCENT stations (533), Manchester (441 and 569), London (417), M1 to M4. Stations excluded: five ASCENT stations (M1, M3). ASCENT three stations to London and Manchester, and between the UK sites (M1 to M4).
Reported: MAE, RMSE, mean error (predicted minus reference), predicted mean / reference mean; change from M1 with intervals. Error by reference level: below 5, 5 to 10, 10 to 20, 20 and above, and the highest tenth of days at each site. Strata by the reference make low days look overpredicted and high days underpredicted for any imperfect predictor, so models are compared with each other within a stratum.
Secondary: a smearing factor (mean of exp(residual)) estimated in the training days only.

## C. Longer blocks and time buffers
M4, M3, M2 minus M1, bias R2 and calibration MAE, ASCENT three stations and their mean, Manchester 441 and 569, London; and M3 minus M1 in the five-station transfer.
1. Blocks of 2 and 4 consecutive calendar weeks, and whole calendar months, in place of 1 week.
2. When a month is excluded, training days within 7 or 14 days of that month are also left out. Weekly resamples.
Few blocks give unreliable intervals (often too narrow), so the number of blocks is shown.

## D. Manchester with both weather sources on the same days
Days of the 441-day sample with at least 18 hours of outdoor weather, and days of the 569-day sample with at least 18 hours of checked PurpleAir weather. Everything but RH and temperature is identical. M1 to M4, bias R2 and MAE, with each source, and the paired difference between sources.

## E. Retained and excluded days; size screening
1. Candidate days: at least 18 hours of PurpleAir, reference and weather and both means at least 1 ug/m3. Retained in the matched (533), five-station (1,176), Manchester (441, 569) and London (417) samples or not. Medians and standardized mean differences (retained minus excluded, over the pooled SD) of reference, PurpleAir, ln ratio, RH and temperature, and the share of days by season. No test of significance. |SMD| above 0.25 is called a difference.
2. Monthly screening of size data against the reference: months, hours and days removed at each site, and the main size outcomes with and without the rule at every site where the rule removes days that could enter them. The 13-day Rubidoux exclusion is kept in both.

## What would weaken a conclusion
- "Aerosol properties explain bias at ASCENT" (M4 minus M1, bias R2): an interval that reaches zero in C.
- "They did not improve calibration at ASCENT on average": a clear reduction in MAE, RMSE or absolute mean error in B or C.
- "They improved calibration at Manchester": an interval that reaches zero in C, or a gain that is present with only one weather source in D.
- "Composition increased error at new stations": an interval that reaches zero in C, or an increase confined to days outside the training range in A.
Each of these will be reported whichever way it comes out.

## Added after the results of A to E
- `7_lookups.R` counts the days affected by the humidity corrections and the reference methods and qualifiers. It tests nothing.
- `8_la_casa_humidity.R` applies the rule of `ascent_purpleair/rh_sensor_plan.md` to the monitors at Denver La Casa. That plan says the site is checked with the same rule, but the check had not been run. No sensor fails, so no result changes.
