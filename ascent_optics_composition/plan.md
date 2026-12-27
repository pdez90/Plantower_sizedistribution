# Composition, water uptake and small-particle attenuation in the PMS5003 optical response (section S)
Written 23 December 2026 (local time; 24 December UTC), before any result of this section was calculated. Changes after this are listed at the end with date and reason.
R only. PurpleAir_EPA, europe_thailand/, EPA RSIG and the PurpleAir API are not touched. Plantower_size is only read. Everything is written here.

## What was already known
This plan is not blind. Known on these same days before writing:
- R2 of the daily PurpleAir/reference ratio on R: 35/24/17% with reduced detection and 40/28/23% with complete detection (Rubidoux/Look Rock/South DeKalb).
- A humidity check (K1, `19_humidity_check.R`; model M6 in `07_nested.R`) with other indices and hygroscopicities. Growing the particles raised R2 of the ratio at Rubidoux (0.24 to 0.50), lowered it at Look Rock (0.28 to 0.23) and at South DeKalb (0.23 to 0.19). The advantage of complete detection grew at Rubidoux, reversed at Look Rock and shrank at South DeKalb.
- The water-uptake correction of Malings et al. (another session): no improvement of the baseline calibration in held-out months.
So the direction of ratio-only results for model C can be guessed. The primary Test 2 result (after baseline predictors that include RH) had not been calculated with these models.

## Step 0. Checks without PurpleAir PM in the optics
0a Reproduce slopes 0.44/0.88/0.33, R2 35/24/17 and 40/28/23, baseline MAE 1.23. Stop if they do not match.
0b Whose RH and temperature each analysis uses. 0c AE33 fields, tape, constants, coverage. 0d ACSM coverage, ion balance. 0e Sensitivity of C_sca and R to k = 0, 0.002, 0.01, 0.03, 0.05 at n = 1.52.

## Data and composition
- 533 station-days of `connect_days.csv` (161 Rubidoux, 159 Look Rock, 213 South DeKalb), plus 75 Queens College and 26 Lawrenceville days, descriptive only. R is computed each hour from the same SMPS hours as the paper and averaged over the day, then logged.
- Hourly ACSM (qc 1) and AE33 (qc 1, or qc 3 only for flag 644A); if an hour is missing, the mean of that day's valid hours. The share of filled hours is reported. Negative values set to 0. If a day has no AE33 at all, it is dropped from every model and the matched subset is reported.
- Sulfate x1.375, nitrate x1.29, chloride x1.51, organics as measured, BC from AE33 880 nm. Measured ammonium is used only to check ion balance.
- One composition for all sizes in an hour (ACSM is about PM1; no size-resolved composition exists).

| Component | n | k | density | kappa |
|---|---|---|---|---|
| Ammonium sulfate | 1.530 | 0 | 1.769 | 0.5 |
| Ammonium nitrate | 1.554 | 0 | 1.720 | 0.6 |
| Organics | 1.550 | 0 | 1.400 | 0.15 |
| Ammonium chloride | 1.53 | 0 | 1.720 (assumed) | 0.5 (assumed) |
| BC | 1.95 | 0.79 | 2.0 | 0 (assumed) |
| Water | 1.331 | 0 | | |

Sources as given in the brief: Aldhaif et al. (literature table), Bond and Bergstrom 2006 (BC, at 550 nm), Hand and Kreidenweis 2002 via Aldhaif (BC density), Cotterell et al. 2017 (water), Malings et al. 2020 Table S1 (kappa). I did not re-read those papers. Most indices were not measured at 657 nm. Volume-weighted mixing.
- Water: G_V = 1 + kappa aw/(1-aw), aw = RH/exp(Kelvin term for 200 nm, Malings Eq. 2), no deliquescence, RH capped at 90%. G_D = G_V^(1/3).
- Sensor humidity: PurpleAir internal RH and temperature (hourly median of kept monitors; day mean if an hour is missing).
- SMPS sample assumed dry. The ASCENT files say "Dryer: N/A", so this is not documented; nor is the humidity at the laser.

## Models
R = signal / dry volume of the measured bins. signal = sum N C_sca(D', m) S(D') P. D' is the diameter in the sensor. S = Table 1 sizing efficiency in every model.

| Model | Index | Diameter |
|---|---|---|
| A | 1.52 + 0.002i | measured |
| B | dry composition | measured |
| C | composition + water | measured x G_D |
| D | as C, dry k solved each hour so that Mie absorption of the measured distribution equals b_abs, dry n held | measured x G_D |
| C-diameter | dry composition | measured x G_D |
| C-index | composition + water | measured |

b_abs = eBC660 x 10.35 x C_builtin/C_true, at standard conditions; the SMPS number is converted to the same conditions with the file's factor. Tape M8060 (C 1.39): C_true primary = mean(1.82, 1.96, 2.50) = 2.093, bracket 1.82 and 2.50. If no k up to 0.5 reaches b_abs, k = 0.5 and the hour is counted.
Attenuation: P*(C_sca) with P*(C_sca(D; 1.52+0.002i)) = P_fig5(D), 1 above the scattering of a 0.30 um particle. Sensitivity: P as a function of wet diameter. "No P" = alpha 0 with the same S.

## Test 1. Attenuation strength
T = S P^alpha, alpha 0, 0.25, 0.5, 1, 2; model A. Size-only days (311/218/261); 533 days as a check. Linear regression of the daily ratio on daily R, one week left out at a time. Held-out R2 (against the station mean) and RMSE for each alpha. Nested: for each held-out week alpha is chosen by leave-one-week-out error in the remaining weeks. Measured diameters and diameters after the scan correction (section P, factor 1.136 in mobility).
**Primary 1:** RMSE of alpha = 1 minus RMSE of nested alpha, averaged over the three stations, measured diameters. Also: alpha 0 against 1, before and after the diameter correction.

## Test 2. Models A to D
**Primary 2:** ln(PurpleAir/reference) ~ ln(reference) + RH + RH2 + T + ln R, fitted at each station, one month left out at a time (the paper's Analysis 1). R2 of held-out months, model C minus model A, both with P, average of three stations.
Secondary/exploratory: B, D, C-diameter, C-index, and all without P; R2 of the ratio on R alone; slope of ln PurpleAir on ln R with the same controls, differences between models, SD of ln R before and after removing the controls, correlation with RH; calibration MAE in held-out months; held-out stations among the three; five stations descriptive; does the advantage of no P shrink from A to C.

## Uncertainty and claims
Whole weeks resampled within station, 1,000 times, all models refitted in each resample, same draws for all models (paired). Copies of a day stay in the same fold. 95% percentile intervals. An improvement is claimed only for the two primary results and only if the interval of the station average excludes zero. Everything else is exploratory. Every cell is reported.

## Sensitivities of C (and D), one at a time
Corrected diameters; P on diameter; Lorentz-Lorenz mixing; Cotterell ammonium sulfate solution index for salts and their water; sensor RH +10 and -10 points; ambient (EPA) RH minus 9.7; SMPS sample at 35% and 50% RH; RH cap 85% and 95%; C_true 1.82 and 2.50; half of b_abs; organics index 1.45 and 1.60; only days with RH below 70%.
Rules set now: (i) the Cotterell polynomial is applied only for aw >= 0.40, because at low aw it falls towards 1.38, below any plausible value; volume mixing is used below. (ii) When the SMPS sample is humid, dry volume = measured/G_V(SMPS) and D' = measured x G_D(sensor)/G_D(SMPS). (iii) With corrected diameters both A and C use them, so C is compared with A on the same sizes.

## Verification
Mie code against published complex-index values; model A against the paper's R; growth against hand values (0.25 um, kappa 0.30: 0.273 um at 50%, 0.325 um at 80%, no curvature); look-up table against direct Mie; both primary results recomputed by a separate script with its own Mie code and no look-up table.

## Changes after writing
- 23 Dec 2026, after Tests 1 and 2 were seen (exploratory, not in the plan): three extra variants to find out what the gain of model C comes from. (a) C with one fixed composition per station (the station's mean volume fractions), so growth changes with RH only. (b) model A plus the day's mean ln growth factor as a separate predictor, without putting it through the optics. (c) model A plus the day's mean ln[aw/(1-aw)], a humidity term with no composition. Reason: C carries information on humidity into a regression that has only RH and RH2, so a gain could be a better humidity curve and not a better optical response.
- 23 Dec 2026: functions moved from 03 and 05 into model_functions.R and test_functions.R; daily values checked to be identical after the move.
