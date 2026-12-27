# Do the measured size distributions support a PMS5003 lower size limit near 0.30 um?
Written 24 December 2026, after the data inventory and before any comparison of counts with size distributions.

## Inventory (no relationship looked at)
- ASCENT: PurpleAir counts (>0.3 um) exist only in quarterly 3-hour snapshots. Hours matched to valid SMPS hours: Rubidoux 14 (5 dates), South DeKalb 9 (3), Look Rock 6 (2), Lawrenceville 3 (1), Queens College 0. Other count files on this computer (first/last days of some monitors, and Downloads/purpleair to July 2021) do not overlap the SMPS record (from July 2023). The rule was at least 200 hours in 20 separate weeks at a station, so ASCENT cannot be tested with counts.
- JPL: counts every 2 minutes, one monitor. This is the only dataset for the test. SEMS runs only in fall 2022 and May 2023.

## Data
Hours with at least 23 of 30 readings, passing the paper's channel A/B rule on PM2.5, with at least 20 SEMS scans, SEMS pulse height of at least 300 mV where recorded, and GRIMM counts. Count = mean of channels A and B, /100 to give particles per cm3 (the sensor reports per 0.1 L).
Predictor N(>Dc), Dc = 0.20 to 0.40 um by 0.01: SEMS from Dc to its upper edge (about 0.42 um) plus GRIMM above it, GRIMM edges converted for 1.52+0.002i as in the paper. Counts interpolated within bins in log diameter. Share from GRIMM reported at every Dc.

## Primary
ln(count) = constant + ln N(>Dc). Leave-one-week-out RMSE. Best Dc = lowest. 95% interval: 1,000 resamples of whole weeks, choice redone each time, copies of a week held out together. Also the range of Dc whose paired RMSE difference from 0.30 has a 95% interval including zero. A best value at 0.20 or 0.40 means the limit is outside the tested range, not that it equals the end.
Beside it: free slope and R2; correlations between ln N(>0.20), (>0.25), (>0.30), (>0.35); median count/N(>Dc) and where it equals 1 (descriptive).

## Can the data tell?
True sharp cutoffs 0.25, 0.30, 0.35, and the gradual figure 5 curve. Simulated ln count = constant + ln N(true) + week effect (normal, SD between weeks of the real residuals) + AR(1) hourly noise (SD and lag-1 correlation of the real residuals within weeks), residuals taken at Dc = 0.30. 500 runs each, same choice. Report share within 0.01 and 0.02 um, median, 5th to 95th percentile. Recovery is called poor if fewer than 80% of runs fall within 0.02 um. If poor, the conclusion is that the limit cannot be identified. The noise is independent of particle size; real errors may not be, so recovery here is a best case.

## Variants, only these
(a) SEMS diameters 10% smaller and 10% larger (what-if; the published 6.7 to 11.5% correction is for TSI SMPS data, which cannot be used here); (b) particles grown with the sensor's RH, kappa 0.30, sample dry, RH cap 90%; (c) sensor RH below 50%.

## Mie equivalents
Diameter with the same total scattering at 0.657 um as a 0.30 um sphere of 1.48+0.011i, for 1.52+0.002i, 1.55, 1.60 and 1.51 (ammonium sulfate).

## Changes after writing
