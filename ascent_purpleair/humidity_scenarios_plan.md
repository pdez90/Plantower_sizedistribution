# Plan: three sources of humidity for the calibration, on identical days

Written 26 December 2026 16:26 MST, before running. Requested on 26 December 2026.

Days: the matched station-days with size and composition (Rubidoux 161, Look Rock 159, South DeKalb 213), hours averaged as in the paper.
Humidity: (1) as reported by the PurpleAirs, median of the monitors; (2) quality controlled, failed sensors left out. At Look Rock this leaves only the second monitor, which read about 5 points low but did not fail, and which covers only part of the days, so (2) is shown there on the days it covers; (3) independent: outdoor dew point at the housing temperature, at every station. South DeKalb has no failed sensor, so (1) and (2) are the same there. (3a) the outdoor monitor's RH itself is a check.
Calibrations of reference PM2.5: the US EPA correction (0.524 PA - 0.0862 RH + 5.75, no fitting) and the local baseline M1 (ln PurpleAir, RH, RH squared, temperature; excluded months).
Reported: MAE by station and mean of stations; the gain of (2) and (3) over (1); beside it the gain of M4 over M1 (optical response, sulfate and nitrate shares) with each humidity. Paired 95% intervals from 2,000 resamples of weeks, coefficients refitted within each excluded-month fit are kept fixed.
Also days with 6 or more hours of false saturation at Look Rock alone, where any gain should be largest. The EPA correction was developed with uncorrected PurpleAir humidity, which reads low, so a better humidity need not lower its error.
