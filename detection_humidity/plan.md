# Water uptake with the humidity where particles are detected: ASCENT stations

Written 26 December 2026 15:58 MST, before any result or humidity value of this test was calculated. Exploratory.
The results for the two humidities already in Table S15 were known: predictive R2 at new stations, water-uptake model minus constant index, -0.37 and +0.36.

## Question
Ouimette (2026, Sensors 26, 7353) found the air where the PMS5003 detects particles about 4.8 C warmer than outside in still air and 3.2 C with a fan, with nearly the outdoor dew point. Does the water-uptake model (C) predict relative measurement bias better than the constant-index model (A) with the RH this implies?

## What the published versions used (read from the code)
- "Housing": RH and temperature reported by the PurpleAir.
- "Outdoor minus 9.7": RH of the regulatory monitor minus 9.7 points. This is an estimate of RH inside the housing made from the outdoor monitor. It is not outdoor RH, and it does not use the 2.7 C difference.
They therefore differ in the source of the measurement as well as in level.

## Versions of RH in model C
| Version | Dew point from | Temperature at detection |
|---|---|---|
| Housing (published) | | |
| Outdoor minus 9.7 (published) | | |
| Detection, main | PurpleAir RH and temperature | housing - 2.7 + 4.8 C |
| Detection, sensitivity | PurpleAir RH and temperature | housing - 2.7 + 3.2 C |
| Detection from outdoor monitor, +4.8 (added here) | regulatory RH and temperature | outdoor + 4.8 C |
| Detection from outdoor monitor, +3.2 (added here) | regulatory RH and temperature | outdoor + 3.2 C |
| Outdoor RH as measured (added here) | | |
The three added versions separate the effect of the source of the measurement from the effect of the RH level. RH at detection = RH x es(T source)/es(T detection), with the Magnus formula of Alduchov and Eskridge (1996).

## Kept the same
The station-days, hours, months, stations, optics, composition, hygroscopicity, 90% RH limit, particle-count reduction, regression (daily housing RH, its square and temperature as predictors), 1,000 resamples of whole weeks and their random draws. Hours without outdoor values use the housing RH, as in the published version. Only the RH in the growth calculation changes.

## Reported
Model C minus model A for every version, whatever the result: predictive R2 at excluded stations and in excluded months, slope, and MAE; each station and the average; 95% intervals. Also the predictive R2 itself, the difference between versions (paired), and the RH values with the share of hours at the limit.
The two published versions must be reproduced exactly first; the script stops if they are not.

## Limits known beforehand
Three stations only, so prediction at new stations means fitting on two. The offsets come from another monitor and place and are applied to every hour. Warmer air does not show that particles have dried. A better score is not evidence of water in particles.

## Changes after writing
- 26 December 2026, after the results were seen: `dew_point_check.R` compares the dew point of the PurpleAir with that of the outdoor monitor, because the source of the humidity turned out to matter as much as its level.
- Correction: outdoor values were missing at Queens College and Lawrenceville only. No hour at the three stations used the replacement.
