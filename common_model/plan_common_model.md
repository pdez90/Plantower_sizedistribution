# Plan: the same physical model evaluation in Manchester, London and at the ASCENT stations

Written 26 December 2026 16:20 MST, before any of these models was fitted. Exploratory: the size data and earlier results at every site have been seen.

## Question
Does the Figure 5 model of Ouimette et al. (2024) (a) work everywhere, (b) work where it is fitted but not carry over to another place, or (c) work poorly at some stations even when fitted there?

## Same at every site
- SMPS alone, bins with midpoints from 0.0166 to 0.604 um, number per bin. Refractive index 1.52 + 0.002i, wavelength 0.657 um.
- Hours with PurpleAir, PurpleAir humidity and temperature, reference PM2.5 and complete SMPS data; days with at least 18 such hours; daily means.
- Outcome: ln(daily mean PurpleAir PM2.5, CF=1). Model: ln(predictor) + RH + RH^2 + temperature, all from inside the PurpleAir housing. Least squares.
- Humidity after the correction of failed sensors (rh_sensor_plan.md). London: its corrected files, to 31 December 2021. Manchester: failed sensors left out.
- Local test: each calendar month predicted from the site's other months.

Sites: Manchester (three periods, because the SMPS level changed on 1 September 2020 and 24 August 2021), London, Rubidoux (without 18-30 July 2024, as in the paper), Look Rock, South DeKalb and Denver La Casa. La Casa has six months and Manchester's last period may have few; both are shown with their number of months.

## Predictors
1. Total volume. 2. Volume below 0.5 um. 3. Figure 5 model. 4. Figure 5 without attenuation below 0.30 um. 5 and 6. The same two after water uptake at the humidity of the laser: dew point from the PurpleAir, laser air 4.8 C warmer than outdoors (housing minus 2.7 plus 4.8 C), kappa 0.30 at every site, water activity up to 0.95, index mixed with water by volume, response taken at the wet diameter. The measured sizes are taken as dry. 0. Weather only, as a floor.

## Table 1, local
R2, RMSE, and paired differences in RMSE from total volume and from the Figure 5 model, with 95% intervals from 2,000 resamples of weeks (fixed excluded-month predictions, as in the UK analysis). Also SD of ln(PurpleAir), because R2 depends on it.

## Table 2, transfer
Coefficients from one site applied unchanged to every other site; and from all other sites together with equal weight per site. Manchester = period to 31 August 2020; the other periods as a check. For each predictor: R2, RMSE, mean error (level), RMSE after the mean error is removed (shape), and the local excluded-month RMSE at the test site. Intervals: weeks resampled at both sites, coefficients refitted, 1,000 times. The level also depends on the calibration of each SMPS and PurpleAir, so a level error alone is not a failure of the optical model.
The same without RH and temperature, since a site's weather can lie outside the range of another's.

## How the answer is read
- Works locally: lower RMSE than weather only, and not clearly worse than total volume (interval of the difference not above zero).
- Shape carries over: RMSE without the mean error at most 1.25 times the local RMSE. Level carries over: mean error within 0.10 on the log scale.
- Results are given per site and pair, also where these limits are missed.

## Checks
kappa 0.20 and 0.40; attenuation as in the ASCENT analysis is not repeated here. Look Rock without the days with 6 or more hours of false saturation.
