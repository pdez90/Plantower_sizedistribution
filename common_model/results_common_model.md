# The same physical model evaluation at Manchester, London and four US stations

Exploratory. The plan was written first (`plan_common_model.md`). Same rules everywhere: SMPS alone (0.017 to 0.60 um), refractive index 1.52 + 0.002i, daily means, outcome ln(PurpleAir PM2.5), RH, RH squared and temperature from the PurpleAir housing, excluded calendar months. Humidity after the correction of failed sensors. Intervals in Tables 1c and 1d come from 2,000 resamples of weeks in which all models are fitted again (columns `_refit_lo` and `_refit_hi` of `common_local.csv`). The columns `_fixed_lo` and `_fixed_hi` keep the predictions of the excluded months, as in the plan. They are narrower, and with them the Figure 5 model was also clearly better than total volume at South DeKalb and in two Manchester periods. Denver La Casa has 112 days in six months.

## Answer to the three possibilities
1. **Fitted locally, the model works everywhere.** The Figure 5 model explained 69 to 95% of the variation in excluded months. Weather alone explained almost nothing except at Rubidoux (24%). The two lowest values are Manchester from September 2020 to August 2021 (69%) and Look Rock (76%), where total volume was no better (70% and 78%).
2. **It adds to total volume at some sites.** The Figure 5 model had a clearly lower error than total volume only at La Casa. At South DeKalb and in two of the three Manchester periods the error was also lower, but the interval includes zero. Without attenuation the error was clearly lower at London, Rubidoux, South DeKalb, La Casa and in the same two Manchester periods. At Look Rock no version was clearly better, with or without growth at the laser.
3. **Coefficients do not carry over in level.** Applied unchanged to another site, predictions were off by 0.66 on average on the log scale (about a factor of two). Total volume has the same error (0.63), so this is not specific to the optical model. The Manchester SMPS, whose level changed twice, gives the largest errors. Among the four US stations the average is 0.26 for the Figure 5 model and 0.32 for total volume.
4. **The shape carries over better when weather terms are left out, but this rests mostly on London.** After removing the mean error, the Figure 5 model alone came within 1.25 times the local error in 25 of 30 pairs, and was clearly better than total volume in 16. With RH and temperature it did so in 7 of 30. The average error rose from 0.34 to 0.40 with weather terms, a difference of 0.06 (0.05, 0.10). Without London the difference is 0.02 (0.00, 0.07), and without La Casa 0.08 (0.06, 0.11). Coefficients fitted at London are what do badly elsewhere (Table 3).
5. **Growth at the laser helps transfer without weather terms.** It lowered the average error from 0.34 to 0.31, by 0.03 (0.02, 0.04), in 29 of 30 pairs and whichever site was left out.

So "the physical model fails to transfer" is not supported. What fails is the absolute level, which also contains the calibration of each SMPS and PurpleAir. Weather terms fitted at London also carry over badly. These data cannot separate the level of the instruments from that of the sensor response.

Not tested: whether the differences between sites are larger than differences between two SMPS of the same type. R2 depends on the spread of PurpleAir values, which is smallest at South DeKalb.

## Table 1a. R2 in excluded months (%)

| Site | Days | Months | SD of ln(PurpleAir) | Weather only | Total volume | Volume below 0.5 um | Figure 5 model | No attenuation | Figure 5 with water at laser RH | No attenuation, water at laser RH |
|---|---|---|---|---|---|---|---|---|---|---|
| Manchester, to Aug 2020 | 208 | 9 | 0.85 | -9.7 | 87.9 | 87.7 | 90.8 | 91.6 | 92.0 | 91.9 |
| Manchester, Sep 2020 to 23 Aug 2021 | 296 | 12 | 0.86 | -6.2 | 69.9 | 70.3 | 68.5 | 70.4 | 69.7 | 70.8 |
| Manchester, from 24 Aug 2021 | 160 | 7 | 0.93 | -38.1 | 88.7 | 88.6 | 90.8 | 91.3 | 91.3 | 91.2 |
| London | 484 | 18 | 0.87 | -7.2 | 92.4 | 92.2 | 93.2 | 94.3 | 94.1 | 94.7 |
| Rubidoux | 311 | 14 | 0.92 | 24.2 | 94.2 | 93.0 | 95.2 | 96.1 | 95.8 | 96.3 |
| Look Rock | 180 | 12 | 0.92 | 1.9 | 77.6 | 77.7 | 76.1 | 79.1 | 79.0 | 80.2 |
| South DeKalb | 261 | 16 | 0.59 | 4.2 | 83.7 | 83.3 | 88.0 | 90.5 | 89.5 | 90.4 |
| Denver La Casa | 112 | 6 | 0.86 | -42.1 | 86.5 | 86.6 | 94.1 | 94.7 | 94.7 | 94.9 |

## Table 1b. RMSE of ln(PurpleAir)

| Site | Weather only | Total volume | Volume below 0.5 um | Figure 5 model | No attenuation | Figure 5 with water at laser RH | No attenuation, water at laser RH |
|---|---|---|---|---|---|---|---|
| Manchester, to Aug 2020 | 0.890 | 0.296 | 0.298 | 0.258 | 0.247 | 0.240 | 0.242 |
| Manchester, Sep 2020 to 23 Aug 2021 | 0.885 | 0.472 | 0.468 | 0.482 | 0.467 | 0.473 | 0.464 |
| Manchester, from 24 Aug 2021 | 1.095 | 0.313 | 0.315 | 0.282 | 0.275 | 0.274 | 0.276 |
| London | 0.895 | 0.238 | 0.241 | 0.226 | 0.206 | 0.210 | 0.199 |
| Rubidoux | 0.798 | 0.221 | 0.242 | 0.200 | 0.181 | 0.187 | 0.175 |
| Look Rock | 0.914 | 0.437 | 0.436 | 0.451 | 0.422 | 0.423 | 0.410 |
| South DeKalb | 0.575 | 0.237 | 0.240 | 0.204 | 0.181 | 0.190 | 0.183 |
| Denver La Casa | 1.026 | 0.316 | 0.315 | 0.209 | 0.198 | 0.198 | 0.194 |

## Table 1c. RMSE minus total volume (95% interval; negative is better)

| Site | Volume below 0.5 um | Figure 5 model | No attenuation | Figure 5 with water at laser RH | No attenuation, water at laser RH |
|---|---|---|---|---|---|
| Manchester, to Aug 2020 | 0.002 (-0.003, 0.008) | -0.038 (-0.096, 0.008) | -0.049 (-0.090, -0.019) | -0.056 (-0.110, -0.017) | -0.054 (-0.093, -0.027) |
| Manchester, Sep 2020 to 23 Aug 2021 | -0.003 (-0.008, 0.001) | 0.011 (-0.036, 0.057) | -0.004 (-0.036, 0.028) | 0.002 (-0.039, 0.043) | -0.007 (-0.035, 0.021) |
| Manchester, from 24 Aug 2021 | 0.002 (-0.003, 0.007) | -0.031 (-0.068, 0.018) | -0.038 (-0.065, -0.009) | -0.039 (-0.074, 0.005) | -0.037 (-0.062, -0.012) |
| London | 0.0034 (-0.0001, 0.0072) | -0.012 (-0.037, 0.011) | -0.032 (-0.052, -0.015) | -0.028 (-0.052, -0.006) | -0.038 (-0.057, -0.023) |
| Rubidoux | 0.020 (0.014, 0.032) | -0.021 (-0.053, 0.012) | -0.041 (-0.061, -0.021) | -0.034 (-0.060, -0.006) | -0.046 (-0.065, -0.029) |
| Look Rock | -0.001 (-0.006, 0.005) | 0.014 (-0.029, 0.059) | -0.015 (-0.046, 0.013) | -0.014 (-0.053, 0.028) | -0.027 (-0.055, 0.001) |
| South DeKalb | 0.003 (-0.001, 0.008) | -0.033 (-0.068, 0.003) | -0.056 (-0.081, -0.031) | -0.047 (-0.076, -0.016) | -0.055 (-0.074, -0.035) |
| Denver La Casa | -0.002 (-0.016, 0.014) | -0.107 (-0.215, -0.032) | -0.119 (-0.216, -0.061) | -0.118 (-0.229, -0.047) | -0.122 (-0.220, -0.066) |

## Table 1d. RMSE minus the Figure 5 model

| Site | No attenuation | Figure 5 with water at laser RH | No attenuation, water at laser RH |
|---|---|---|---|
| Manchester, to Aug 2020 | -0.011 (-0.029, 0.011) | -0.018 (-0.031, -0.006) | -0.016 (-0.041, 0.012) |
| Manchester, Sep 2020 to 23 Aug 2021 | -0.0148 (-0.0329, -0.0002) | -0.009 (-0.017, -0.002) | -0.018 (-0.041, 0.001) |
| Manchester, from 24 Aug 2021 | -0.007 (-0.030, 0.009) | -0.008 (-0.020, 0.002) | -0.006 (-0.035, 0.015) |
| London | -0.020 (-0.028, -0.012) | -0.016 (-0.021, -0.011) | -0.027 (-0.037, -0.016) |
| Rubidoux | -0.019 (-0.036, -0.005) | -0.013 (-0.021, -0.007) | -0.025 (-0.047, -0.007) |
| Look Rock | -0.029 (-0.047, -0.014) | -0.028 (-0.045, -0.016) | -0.041 (-0.066, -0.020) |
| South DeKalb | -0.023 (-0.038, -0.009) | -0.013 (-0.023, -0.004) | -0.021 (-0.043, -0.001) |
| Denver La Casa | -0.011 (-0.044, 0.013) | -0.011 (-0.025, -0.004) | -0.015 (-0.051, 0.013) |

## Table 2a. Coefficients of one site applied to another, average of 30 site pairs

| RH and temperature | Predictor | RMSE unchanged | Mean absolute level error | Pairs with level error within 0.10 | RMSE after level removed | Fitted at the site | Pairs within 1.25 times the local RMSE | Pairs clearly better than total volume (shape) | Pairs clearly worse |
|---|---|---|---|---|---|---|---|---|---|
| yes | Weather only | 1.00 | 0.41 | 3 of 30 | 0.89 | 0.85 | 27 of 30 | 0 | 26 |
| yes | Total volume | 0.80 | 0.63 | 3 of 30 | 0.42 | 0.29 | 11 of 30 | 0 | 0 |
| yes | Volume below 0.5 um | 0.77 | 0.60 | 3 of 30 | 0.42 | 0.30 | 12 of 30 | 8 | 1 |
| yes | Figure 5 model | 0.82 | 0.66 | 2 of 30 | 0.40 | 0.26 | 7 of 30 | 7 | 7 |
| yes | No attenuation | 0.79 | 0.65 | 2 of 30 | 0.38 | 0.24 | 6 of 30 | 14 | 4 |
| yes | Figure 5 with water at laser RH | 0.81 | 0.67 | 2 of 30 | 0.38 | 0.24 | 6 of 30 | 11 | 5 |
| yes | No attenuation, water at laser RH | 0.79 | 0.65 | 3 of 30 | 0.38 | 0.23 | 5 of 30 | 16 | 4 |
| no | Total volume | 0.83 | 0.69 | 1 of 30 | 0.37 | 0.36 | 27 of 30 | 0 | 0 |
| no | Volume below 0.5 um | 0.80 | 0.66 | 2 of 30 | 0.38 | 0.36 | 27 of 30 | 2 | 7 |
| no | Figure 5 model | 0.80 | 0.68 | 1 of 30 | 0.34 | 0.32 | 25 of 30 | 16 | 0 |
| no | No attenuation | 0.79 | 0.68 | 1 of 30 | 0.33 | 0.31 | 24 of 30 | 24 | 0 |
| no | Figure 5 with water at laser RH | 0.73 | 0.62 | 1 of 30 | 0.31 | 0.29 | 24 of 30 | 22 | 0 |
| no | No attenuation, water at laser RH | 0.74 | 0.64 | 1 of 30 | 0.30 | 0.28 | 24 of 30 | 24 | 0 |

## Table 2b. One site left out, coefficients from the other five

| RH and temperature | Site left out | Predictor | R2 | RMSE | Mean error (level) | RMSE after level removed | Fitted at the site |
|---|---|---|---|---|---|---|---|
| yes | Manchester, to Aug 2020 | Total volume | -0.29 | 0.97 | -0.912 (-1.023, -0.797) | 0.320 (0.277, 0.366) | 0.30 |
| yes | Manchester, to Aug 2020 | Figure 5 model | -0.38 | 1.00 | -0.939 (-1.061, -0.814) | 0.337 (0.292, 0.382) | 0.26 |
| yes | Manchester, to Aug 2020 | No attenuation | -0.41 | 1.01 | -0.961 (-1.072, -0.848) | 0.306 (0.266, 0.349) | 0.25 |
| yes | Manchester, to Aug 2020 | No attenuation, water at laser RH | -0.43 | 1.02 | -0.974 (-1.081, -0.864) | 0.296 (0.256, 0.337) | 0.24 |
| yes | London | Total volume | 0.81 | 0.38 | -0.160 (-0.237, -0.084) | 0.341 (0.293, 0.387) | 0.24 |
| yes | London | Figure 5 model | 0.81 | 0.38 | -0.064 (-0.144, 0.016) | 0.370 (0.327, 0.412) | 0.23 |
| yes | London | No attenuation | 0.83 | 0.36 | -0.103 (-0.181, -0.027) | 0.346 (0.302, 0.390) | 0.21 |
| yes | London | No attenuation, water at laser RH | 0.82 | 0.36 | -0.122 (-0.198, -0.046) | 0.341 (0.296, 0.382) | 0.20 |
| yes | Rubidoux | Total volume | 0.88 | 0.32 | 0.150 (0.039, 0.250) | 0.280 (0.236, 0.334) | 0.22 |
| yes | Rubidoux | Figure 5 model | 0.87 | 0.33 | 0.206 (0.113, 0.290) | 0.261 (0.220, 0.312) | 0.20 |
| yes | Rubidoux | No attenuation | 0.89 | 0.30 | 0.177 (0.081, 0.256) | 0.247 (0.204, 0.301) | 0.18 |
| yes | Rubidoux | No attenuation, water at laser RH | 0.90 | 0.30 | 0.168 (0.071, 0.248) | 0.245 (0.202, 0.300) | 0.18 |
| yes | Look Rock | Total volume | 0.50 | 0.65 | 0.378 (0.267, 0.493) | 0.529 (0.416, 0.641) | 0.44 |
| yes | Look Rock | Figure 5 model | 0.56 | 0.61 | 0.313 (0.199, 0.424) | 0.522 (0.398, 0.640) | 0.45 |
| yes | Look Rock | No attenuation | 0.54 | 0.63 | 0.363 (0.249, 0.467) | 0.510 (0.389, 0.624) | 0.42 |
| yes | Look Rock | No attenuation, water at laser RH | 0.52 | 0.64 | 0.388 (0.274, 0.498) | 0.506 (0.391, 0.617) | 0.41 |
| yes | South DeKalb | Total volume | 0.42 | 0.45 | 0.367 (0.293, 0.438) | 0.255 (0.221, 0.295) | 0.24 |
| yes | South DeKalb | Figure 5 model | 0.64 | 0.35 | 0.257 (0.189, 0.320) | 0.239 (0.205, 0.279) | 0.20 |
| yes | South DeKalb | No attenuation | 0.59 | 0.37 | 0.301 (0.237, 0.363) | 0.222 (0.190, 0.262) | 0.18 |
| yes | South DeKalb | No attenuation, water at laser RH | 0.56 | 0.39 | 0.322 (0.254, 0.385) | 0.219 (0.187, 0.259) | 0.18 |
| yes | Denver La Casa | Total volume | 0.69 | 0.48 | -0.022 (-0.214, 0.160) | 0.479 (0.379, 0.567) | 0.32 |
| yes | Denver La Casa | Figure 5 model | 0.74 | 0.44 | 0.038 (-0.119, 0.215) | 0.437 (0.345, 0.526) | 0.21 |
| yes | Denver La Casa | No attenuation | 0.75 | 0.43 | 0.012 (-0.144, 0.183) | 0.431 (0.342, 0.517) | 0.20 |
| yes | Denver La Casa | No attenuation, water at laser RH | 0.75 | 0.43 | -0.002 (-0.158, 0.169) | 0.430 (0.342, 0.514) | 0.19 |
| no | Manchester, to Aug 2020 | Total volume | -0.41 | 1.01 | -0.958 (-1.079, -0.836) | 0.319 (0.262, 0.371) | 0.31 |
| no | Manchester, to Aug 2020 | Figure 5 model | -0.53 | 1.05 | -1.014 (-1.123, -0.900) | 0.280 (0.240, 0.314) | 0.27 |
| no | Manchester, to Aug 2020 | No attenuation | -0.54 | 1.06 | -1.022 (-1.126, -0.906) | 0.265 (0.224, 0.305) | 0.26 |
| no | Manchester, to Aug 2020 | No attenuation, water at laser RH | -0.58 | 1.07 | -1.039 (-1.137, -0.934) | 0.250 (0.217, 0.282) | 0.25 |
| no | London | Total volume | 0.64 | 0.52 | -0.344 (-0.427, -0.261) | 0.392 (0.347, 0.436) | 0.32 |
| no | London | Figure 5 model | 0.72 | 0.46 | -0.247 (-0.330, -0.165) | 0.384 (0.342, 0.424) | 0.34 |
| no | London | No attenuation | 0.71 | 0.47 | -0.281 (-0.362, -0.202) | 0.373 (0.331, 0.412) | 0.32 |
| no | London | No attenuation, water at laser RH | 0.75 | 0.43 | -0.255 (-0.330, -0.180) | 0.351 (0.311, 0.387) | 0.31 |
| no | Rubidoux | Total volume | 0.70 | 0.50 | 0.279 (0.182, 0.376) | 0.419 (0.360, 0.481) | 0.30 |
| no | Rubidoux | Figure 5 model | 0.70 | 0.50 | 0.335 (0.243, 0.416) | 0.371 (0.300, 0.441) | 0.26 |
| no | Rubidoux | No attenuation | 0.73 | 0.48 | 0.310 (0.222, 0.391) | 0.366 (0.297, 0.434) | 0.25 |
| no | Rubidoux | No attenuation, water at laser RH | 0.77 | 0.44 | 0.293 (0.212, 0.366) | 0.324 (0.261, 0.385) | 0.22 |
| no | Look Rock | Total volume | 0.52 | 0.64 | 0.200 (0.083, 0.321) | 0.604 (0.475, 0.721) | 0.58 |
| no | Look Rock | Figure 5 model | 0.60 | 0.58 | 0.172 (0.063, 0.279) | 0.558 (0.430, 0.675) | 0.53 |
| no | Look Rock | No attenuation | 0.58 | 0.60 | 0.203 (0.095, 0.312) | 0.560 (0.432, 0.674) | 0.53 |
| no | Look Rock | No attenuation, water at laser RH | 0.60 | 0.58 | 0.253 (0.149, 0.356) | 0.522 (0.397, 0.633) | 0.46 |
| no | South DeKalb | Total volume | 0.67 | 0.34 | 0.190 (0.121, 0.261) | 0.279 (0.227, 0.328) | 0.25 |
| no | South DeKalb | Figure 5 model | 0.77 | 0.28 | 0.120 (0.058, 0.180) | 0.257 (0.212, 0.301) | 0.21 |
| no | South DeKalb | No attenuation | 0.75 | 0.29 | 0.160 (0.100, 0.220) | 0.244 (0.197, 0.289) | 0.19 |
| no | South DeKalb | No attenuation, water at laser RH | 0.72 | 0.31 | 0.215 (0.155, 0.275) | 0.223 (0.183, 0.262) | 0.19 |
| no | Denver La Casa | Total volume | 0.38 | 0.68 | 0.431 (0.270, 0.608) | 0.526 (0.438, 0.602) | 0.36 |
| no | Denver La Casa | Figure 5 model | 0.44 | 0.64 | 0.421 (0.283, 0.582) | 0.488 (0.402, 0.570) | 0.29 |
| no | Denver La Casa | No attenuation | 0.46 | 0.63 | 0.407 (0.269, 0.568) | 0.483 (0.397, 0.561) | 0.28 |
| no | Denver La Casa | No attenuation, water at laser RH | 0.58 | 0.56 | 0.314 (0.183, 0.470) | 0.458 (0.373, 0.531) | 0.25 |

## Table 3. Average RMSE after the level is removed, over site pairs, and without one site

Weeks are resampled within each site and every pair is refitted. The intervals cover the days at these six sites. They do not cover the choice of sites, and pairs that share a site are not independent.

| Site left out | Pairs | Comparison | First | Second | Difference (95% interval) | Pairs where the first is lower |
|---|---|---|---|---|---|---|
| none | 30 | Figure 5 + weather minus Figure 5 | 0.403 | 0.339 | 0.064 (0.045, 0.103) | 9 |
| none | 30 | Figure 5 with growth minus Figure 5 + weather | 0.307 | 0.403 | -0.096 (-0.133, -0.079) | 27 |
| none | 30 | Figure 5 with growth minus Figure 5 | 0.307 | 0.339 | -0.032 (-0.042, -0.024) | 29 |
| none | 30 | Total volume + weather minus Total volume | 0.422 | 0.374 | 0.049 (0.009, 0.120) | 12 |
| none | 30 | Figure 5 with growth + weather minus Figure 5 with growth | 0.385 | 0.307 | 0.078 (0.060, 0.112) | 5 |
| Manchester, to Aug 2020 | 20 | Figure 5 + weather minus Figure 5 | 0.421 | 0.356 | 0.064 (0.041, 0.108) | 8 |
| Manchester, to Aug 2020 | 20 | Figure 5 with growth minus Figure 5 + weather | 0.320 | 0.421 | -0.101 (-0.143, -0.079) | 18 |
| Manchester, to Aug 2020 | 20 | Figure 5 with growth minus Figure 5 | 0.320 | 0.356 | -0.036 (-0.049, -0.026) | 19 |
| Manchester, to Aug 2020 | 20 | Total volume + weather minus Total volume | 0.439 | 0.385 | 0.053 (0.008, 0.140) | 8 |
| Manchester, to Aug 2020 | 20 | Figure 5 with growth + weather minus Figure 5 with growth | 0.404 | 0.320 | 0.084 (0.063, 0.122) | 3 |
| London | 20 | Figure 5 + weather minus Figure 5 | 0.353 | 0.335 | 0.018 (-0.001, 0.067) | 7 |
| London | 20 | Figure 5 with growth minus Figure 5 + weather | 0.298 | 0.353 | -0.055 (-0.102, -0.039) | 18 |
| London | 20 | Figure 5 with growth minus Figure 5 | 0.298 | 0.335 | -0.037 (-0.049, -0.027) | 20 |
| London | 20 | Total volume + weather minus Total volume | 0.419 | 0.384 | 0.034 (-0.011, 0.118) | 11 |
| London | 20 | Figure 5 with growth + weather minus Figure 5 with growth | 0.339 | 0.298 | 0.041 (0.023, 0.084) | 4 |
| Rubidoux | 20 | Figure 5 + weather minus Figure 5 | 0.419 | 0.356 | 0.063 (0.040, 0.111) | 6 |
| Rubidoux | 20 | Figure 5 with growth minus Figure 5 + weather | 0.324 | 0.419 | -0.095 (-0.142, -0.076) | 17 |
| Rubidoux | 20 | Figure 5 with growth minus Figure 5 | 0.324 | 0.356 | -0.032 (-0.044, -0.023) | 19 |
| Rubidoux | 20 | Total volume + weather minus Total volume | 0.448 | 0.389 | 0.059 (0.008, 0.158) | 7 |
| Rubidoux | 20 | Figure 5 with growth + weather minus Figure 5 with growth | 0.401 | 0.324 | 0.076 (0.056, 0.119) | 4 |
| Look Rock | 20 | Figure 5 + weather minus Figure 5 | 0.381 | 0.304 | 0.077 (0.055, 0.119) | 6 |
| Look Rock | 20 | Figure 5 with growth minus Figure 5 + weather | 0.284 | 0.381 | -0.097 (-0.139, -0.075) | 17 |
| Look Rock | 20 | Figure 5 with growth minus Figure 5 | 0.284 | 0.304 | -0.020 (-0.026, -0.013) | 20 |
| Look Rock | 20 | Total volume + weather minus Total volume | 0.393 | 0.334 | 0.059 (0.022, 0.133) | 8 |
| Look Rock | 20 | Figure 5 with growth + weather minus Figure 5 with growth | 0.366 | 0.284 | 0.081 (0.059, 0.118) | 4 |
| South DeKalb | 20 | Figure 5 + weather minus Figure 5 | 0.446 | 0.369 | 0.077 (0.053, 0.122) | 5 |
| South DeKalb | 20 | Figure 5 with growth minus Figure 5 + weather | 0.331 | 0.446 | -0.115 (-0.159, -0.094) | 19 |
| South DeKalb | 20 | Figure 5 with growth minus Figure 5 | 0.331 | 0.369 | -0.038 (-0.051, -0.027) | 19 |
| South DeKalb | 20 | Total volume + weather minus Total volume | 0.461 | 0.402 | 0.059 (0.010, 0.149) | 6 |
| South DeKalb | 20 | Figure 5 with growth + weather minus Figure 5 with growth | 0.426 | 0.331 | 0.094 (0.073, 0.135) | 2 |
| Denver La Casa | 20 | Figure 5 + weather minus Figure 5 | 0.398 | 0.316 | 0.082 (0.063, 0.106) | 4 |
| Denver La Casa | 20 | Figure 5 with growth minus Figure 5 + weather | 0.286 | 0.398 | -0.112 (-0.136, -0.093) | 19 |
| Denver La Casa | 20 | Figure 5 with growth minus Figure 5 | 0.286 | 0.316 | -0.030 (-0.043, -0.020) | 19 |
| Denver La Casa | 20 | Total volume + weather minus Total volume | 0.374 | 0.347 | 0.027 (-0.001, 0.056) | 8 |
| Denver La Casa | 20 | Figure 5 with growth + weather minus Figure 5 with growth | 0.375 | 0.286 | 0.089 (0.072, 0.110) | 3 |
