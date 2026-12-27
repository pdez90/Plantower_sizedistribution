# Attenuation and water uptake, two by two: ASCENT stations

Written 26 December 2026 16:05 MST, before the RMSE differences, the interaction and the ln(PurpleAir) outcome were calculated. Exploratory. Requested by the lead author.
Not blind: the predictive R2 of relative bias for all four models was already in `model_values.csv` from the humidity test, and I had seen it.

## Question
Does removing the assumed attenuation of small particles still improve prediction once particle growth at the humidity of the laser is included?

| | Figure 5 attenuation | No attenuation |
|---|---|---|
| No water uptake | A | B |
| Water uptake at laser RH | C | D |

"No attenuation" removes only the reduction in detected particles below 0.30 um. The lower sensitivity to large particles (Table 1 of Ouimette et al. 2024) stays in all four models.

- A and B: index 1.52 + 0.002i, measured diameters, as in the paper.
- C and D: index from daily composition plus water, diameters with growth, as model C in the paper. C and A therefore also differ in the dry index. A second set uses the dry composition index in A and B (model B of the paper), so that growth is the only change.
- Laser RH: from the PurpleAir at +4.8 C (main) and +3.2 C; from the outdoor monitor at +4.8 C and +3.2 C.

## Outcomes
1. Relative measurement bias, ln(PurpleAir/reference), from ln(reference), housing RH, its square, housing temperature and ln(R).
2. ln(PurpleAir PM2.5), from ln(calculated signal), RH, its square and temperature: the outcome used at Manchester and London. Signal is the daily mean of the hourly signal, not divided by volume. No reference PM2.5 enters.

## Rules
The same 518 station-days, predictors, folds and draws for all four models. Excluded months within each station, and new stations (fitted on the other two with equal station weight). Mean of the three stations with equal weight, and each station. RMSE on the log scale. 1,000 resamples of whole weeks within station, all models refitted, paired. 95% percentile intervals.
Reported: R2 and RMSE of each model; RMSE differences B-A, C-A, D-B, D-C (negative = the first is better) and the interaction (D-C)-(B-A) (positive = removing attenuation helps less once growth is included).

## Reading, fixed now
- D-C interval includes zero while B-A is clearly negative: growth could account for much of the apparent attenuation discrepancy.
- D-C clearly negative: growth alone does not explain it.
- D worse than both B and C: the two changes may compensate for the same discrepancy.
- B-A itself not clear: the data cannot answer the question for that outcome.
The answer is taken from outcome and validation separately, and every cell is reported.
