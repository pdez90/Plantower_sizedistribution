# Table Mountain (BOS): analysis plan

Written 26 December 2026, after checking file structure, coverage and distributions of each variable, and before comparing any calculated value with the nephelometer or the PurpleAir. The ASCENT, JPL and Manchester results were already known, and the 2022 paper reports r2 = 0.97 between CH1 and measured fine scattering and 0.90 between CH1 and an earlier version of the model. This is a reanalysis of data Ouimette and co-authors used, not an independent validation.

**Question.** When the PMS5003 model misses, is the error in the calculated scattering or in the assumed sensor response?

## Data
Zenodo 5764982: `bos_dmps.csv` (40 mobility diameters, 0.010-0.800 um, dN/dlogD), `bos_neph_and_ambient.csv` (submicron and sub-10 um scattering, 550 and 700 nm), `bos_pa.csv` (one gently heated PurpleAir, sensors A and B). Overlap 13 Feb 2020 to 6 Jan 2021. No reference PM2.5, so measurement bias cannot be tested.
- Bin width 0.0488 in log10 D. Nephelometer and DMPS are at 0 C and 1013 hPa; for Part 2 they are converted to the PurpleAir's temperature and pressure.
- PurpleAir value: mean of A and B, PM2.5 CF=1. Second outcome: mean of the two >0.3 um counts (CH1), which has no floor at zero.

## Part 1. Calculated against measured scattering (hourly)
Total Mie scattering at 550 and 700 nm from sizes 0.01-0.8 um, for 1.53+0.017i (used in the 2022 paper) and 1.52+0.002i (ours), against submicron scattering. The impactor's 1 um aerodynamic cut is about 0.8 um geometric for a density near 1.5, so the ranges nearly match. Hours with measured submicron scattering at 550 nm of at least 5 Mm-1 are primary; all hours are secondary.
- Level: median calculated/measured. "Closes" means 0.80-1.25.
- Hourly variation: R2 in logs and the 10th-90th percentile range of the ratio.
- Wavelength: 700/550 ratio, calculated against measured.
- Does the ratio drift by month or with particle size?

## Part 2. What predicts the PurpleAir (daily, at least 18 h)
Same method as Manchester: ln(PurpleAir) on ln(predictor), RH, RH2 and temperature; each calendar month predicted from the others; 95% intervals from resampling weeks (5,000). All at 657 nm, 1.52+0.002i, cutoffs and response functions fixed from Manchester.
Predictors: (1) measured submicron scattering, interpolated to 657 nm; (2) Mie scattering with a perfect sensor; (3) Figure 5-informed model S x P; (4) Equation 16; (5) S only, no attenuation below 0.30 um; (6) P only; (7) volume below 0.5 um; (8) total volume to 0.8 um.
**Test that separates the two errors:** (9) and (10) measured scattering multiplied by the modeled sensor fraction, (3)/(2) and (4)/(2). If the response function is right, it should improve on measured scattering alone, with the optics no longer in question.
Attenuation strength alpha (0-2) chosen without the predicted month.
Primary days: measured submicron scattering at 550 nm of at least 5 Mm-1. Secondary: all days with a PurpleAir value above zero; without August-October (smoke); hourly.

## Reading the result
- (2) much worse than (1): the calculated scattering is at fault. - (2) close to (1), (3) worse than (2), and (9) worse than (1): the sensor response is at fault. - (7) ahead of (1): volume carries information scattering does not.

## Limits
Sizes stop at 0.8 um, so coarse particles cannot be tested. One PurpleAir. The files and paper pages checked do not say whether the DMPS sample was dried.
Anything added after seeing results will be labelled.
