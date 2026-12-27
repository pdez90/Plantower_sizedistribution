# Attenuation and water uptake, two by two: ASCENT stations

Exploratory. Plan: `plan_two_by_two.md`. Average of Rubidoux, Look Rock and South DeKalb, 518 days. RMSE on the log scale; 95% intervals from 1,000 resamples of weeks. PurpleAir humidity after the correction of failed sensors. Laser RH here is from the PurpleAir at +4.8 C; the other three versions are in `two_by_two_differences.csv`.

A: attenuation, no growth. B: no attenuation, no growth. C: attenuation, growth at laser RH. D: no attenuation, growth at laser RH.

## Predictive R2

| Outcome, validation | A | B | C | D |
|---|---|---|---|---|
| ln(PurpleAir), excluded months | 0.861 | 0.879 | 0.881 | 0.892 |
| ln(PurpleAir), new stations | 0.717 | 0.752 | 0.775 | 0.793 |
| Relative bias, excluded months | 0.415 | 0.427 | 0.445 | 0.456 |
| Relative bias, new stations | -0.57 | -0.53 | -0.76 | -0.77 |

## RMSE differences (negative = first is better)

| | ln(PurpleAir), excluded months | ln(PurpleAir), new stations | Relative bias, excluded months | Relative bias, new stations |
|---|---|---|---|---|
| RMSE of A | 0.256 | 0.377 | 0.274 | 0.404 |
| B-A | -0.017 (-0.029, -0.008) | -0.025 (-0.038, -0.012) | -0.003 (-0.007, 0.000) | -0.005 (-0.017, 0.008) |
| C-A | -0.018 (-0.026, -0.013) | -0.038 (-0.053, -0.023) | -0.008 (-0.013, -0.003) | 0.014 (-0.003, 0.027) |
| D-B | -0.012 (-0.019, -0.006) | -0.028 (-0.040, -0.017) | -0.008 (-0.014, -0.002) | 0.022 (0.006, 0.036) |
| D-C | -0.010 (-0.023, -0.001) | -0.016 (-0.028, -0.003) | -0.003 (-0.007, 0.000) | 0.004 (-0.008, 0.016) |
| (D-C)-(B-A) | 0.007 (0.004, 0.009) | 0.010 (0.005, 0.015) | 0.000 (-0.002, 0.002) | 0.008 (0.004, 0.014) |

## Reading
- **PurpleAir PM2.5, the outcome used in the UK.** Growth at laser RH reduced the benefit of removing attenuation by about 40% in both tests. The remainder was still clear. D had the lowest error in both.
- **Part of that is not water.** A and B use a fixed index of 1.52; C and D use the daily composition as well as water. With the dry composition index in all four, the interaction was 0.003 (0.002, 0.005) in excluded months and 0.001 (-0.002, 0.003) at new stations.
- **Relative bias.** Removing attenuation changed the error very little, with or without growth, so this outcome cannot answer the question.
- **Source of the laser RH.** With RH from the outdoor monitor, D-C was similar: -0.011 (-0.023, -0.002) and -0.013 (-0.026, -0.001). The effect of growth itself at new stations did depend on the source: with RH from the outdoor monitor at +3.2 C it was not clear, and with the dry composition index in A and B it increased the error at both temperatures.
