# Water uptake with the humidity where particles are detected: ASCENT stations

Exploratory. Plan written before the calculation (`plan.md`). Model C (water uptake) minus model A (constant index), average of Rubidoux, Look Rock and South DeKalb, 518 days. Change in predictive R2 of relative measurement bias, with 95% intervals. PurpleAir humidity after the correction of failed sensors (`ascent_purpleair/rh_sensor_plan.md`).

| RH used in model C | Mean RH (%) | New stations | Excluded months |
|---|---|---|---|
| Inside the housing (main analysis) | 54 | -0.31 (-0.61, -0.10) | 0.040 (0.012, 0.072) |
| Outdoor monitor minus 9.7 points (main analysis) | 59 | 0.46 (0.20, 0.89) | 0.058 (0.025, 0.105) |
| **At detection, +4.8 C, from PurpleAir** | 47 | -0.19 (-0.40, -0.04) | 0.030 (0.012, 0.053) |
| At detection, +3.2 C, from PurpleAir | 52 | -0.27 (-0.54, -0.08) | 0.036 (0.010, 0.065) |
| At detection, +4.8 C, from outdoor monitor | 51 | 0.11 (-0.02, 0.28) | 0.033 (0.016, 0.057) |
| At detection, +3.2 C, from outdoor monitor | 56 | 0.21 (0.05, 0.45) | 0.040 (0.019, 0.071) |
| Outdoor monitor, as measured | 69 | 0.42 (0.19, 0.80) | 0.041 (0.001, 0.085) |

Predictive R2 at new stations was negative on average for every version, including model A (-0.57).

## Reading
- With humidity at detection taken from the PurpleAir, water uptake made predictions at new stations worse than a constant index. It was less harmful than with housing RH because the air is drier and the model adds less water.
- The change of sign does not come from the RH level alone. At +4.8 C, the two sources differ by 0.30 (0.18, 0.50) in R2 at new stations, although mean RH differs by 3 points.
- Most of the average comes from South DeKalb. There the PurpleAir dew point was 1.6 C lower than the outdoor one, against +0.9 C at Rubidoux. At Look Rock both sources now use the outdoor dew point, because its PurpleAir humidity sensors failed. Each source therefore ranks the stations differently, and prediction at a new station depends on that.
- "Outdoor minus 9.7" is an estimate of RH inside the housing made from the outdoor monitor. It is not outdoor RH.
- In excluded months, the gain was positive for every version.

Without the reduction in detected small particles, the changes had the same signs (`model_C_minus_A.csv`, attenuation = noP).
