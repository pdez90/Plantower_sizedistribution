# Failed humidity sensors in the PurpleAirs: rule and replacement

Written 26 December 2026 16:17 MST, after the check of the sensors and before any model was rerun with corrected values.

## How a failed sensor is identified
Every monitor within 350 m of a station, month by month (UTC), in months with at least 100 hours that have a reading and outdoor RH and temperature. The expected RH is the RH the housing would have with the outdoor dew point and the monitor's own temperature (Magnus formula). A sensor fails in a month if any of these holds:
1. At least 5% of the hours in which less than 90% was expected read 99% or more (false saturation).
2. The correlation of the reading with the expected RH is below 0.8.
3. The median difference from the expected RH is larger than 15 points.
From its first failing month on, all readings of that sensor are left out: a drifting sensor does not recover.
Queens College has no outdoor temperature nearby; its sensors were compared with outdoor RH only, and none is left out. Denver La Casa is checked with the same rule. (Note of 29 December 2026: this check was first run on that day, in `robustness_checks/8_la_casa_humidity.R`. No sensor fails.)

## What replaces the readings
- Where other monitors report in the same hours, the readings of the failed sensor are set to missing and the median of the others is used.
- At a station where the other sensors do not cover the hours (Look Rock), all hours use the expected RH: outdoor dew point at the temperature inside the housing. All hours, not only the failed ones, so that a day does not mix two sensors with different offsets. Values are limited to 100%.
- In hours without outdoor RH or temperature the dew point is interpolated between the nearest hours, for gaps of up to 30 hours. (Added after the first run of the correction, before any result was looked at: without it one station-day, 23 January 2024, was lost.)
- Hours without a reading stay without a value, so that no station-day is added. Hours that lose their value are counted.

## Not changed
PurpleAir PM2.5, temperature, all other data, all models, resamples and seeds. Reported readings are kept in the column pa_rh_reported.

## Sensitivity checks
Look Rock days with 6 or more false hours at 99% or more left out; outdoor RH and temperature at every station (already part of composition_transfer.R).
