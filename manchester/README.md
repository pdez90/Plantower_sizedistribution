# Manchester analysis: scripts, run order and inputs

Everything is in R. From this folder:

    Rscript run_all.R <ZEN> <CEDA>     # rebuilds everything from the raw files
    Rscript run_all.R                  # starts from the hourly and daily tables already in this folder

- `<ZEN>`: folder holding `ref.csv` and `sens.csv` from Zenodo record 10775692 (QUANT).
- `<CEDA>`: local copy of the OSCA archive, `.../badc/osca/data/manchester` (2.9 GB, free CEDA account), with the folders `OSCA_Manc_FIDAS_Distribution`, `OSCA_MAQS_SMPS-CPC_aerosol`, `OSCA_MAQS_CPC_aerosol_conc`, `OSCA_MAQS_ACSM_non-refractory`, `OSCA_MAQS_AE33_BC_UVPM`, `OSCA_MAQS_XACT_elemental_comp`.
- R packages: `data.table`, `ggplot2`, `patchwork`; `ncdf4` only for the CEDA step.
- Time: about 25 minutes from the tables; the CEDA step adds the time to read 2.9 GB.

Licences and citations for the data are in `DATA_SOURCES_AND_LICENCES.md`.

## Run order

| Step | Script | Reads | Writes |
|---|---|---|---|
| 1 | `01_quant_purpleair_tables.R <ZEN> .` | `ref.csv`, `sens.csv` | `hourly_air.csv`, `hourly_purpleair_by_monitor.csv`, `quant_purpleair_unit_qc.csv`, `manchester_usable_hours.csv` |
| 2 | `02_ceda_hourly_sizes.R <CEDA> .` | SMPS and FIDAS NetCDF | `smps_hourly.csv.gz`, `fidas_hourly.csv.gz`, `fidasall_hourly.csv.gz` |
| 3 | `03_ceda_composition_daily.R <CEDA> .` | ACSM, AE33, XACT NetCDF | `manchester_composition_daily.csv`, `manchester_composition_daily_goodonly.csv` |
| 4 | `04_ceda_counter_hourly.R <CEDA> .` | standalone counter NetCDF | `manchester_cpc_hourly.csv` |
| 5 | `manchester_main_tests.R`, `manchester_ratio_and_simulation.R`, `manchester_truncation_check.R`, `manchester_added_checks.R`, `manchester_figures.R` (one R session, this order; they share objects) | tables from steps 1 and 2 | main result tables, `figure1.png` to `figure3.png` |
| 6 | `manchester_followup_checks.R` | tables from steps 1 and 2 | `manchester_followup_*.csv`, `figure4_followup_checks.png`, `intermediate/mie_response.RData` |
| 7 | `manchester_composition_and_instrument_checks.R` | steps 1 to 3, `intermediate/mie_response.RData` | composition, attenuation and FIDAS/SMPS tables, `figure5_composition_and_instruments.png`, files in `intermediate/` |
| 8 | `manchester_acsm_sensitivity.R` | step 3 tables, the shared set-up of step 7, `intermediate/composition_hourly_signals_main.rds` | `manchester_acsm_sensitivity.csv` |
| 9 | `manchester_flags_counter_calibration.R` | steps 1 to 4 | flag, counter-comparison and calibration tables |
| 10 | `manchester_period_boundary.R` | steps 1 and 2, step 3 table, `manchester_calibration_days.csv`, `manchester_pa_weather.csv` | `manchester_period_boundary.csv`, `manchester_day_counts.csv` |
| 11 | `manchester_small_particle_weight.R` | steps 1 and 2 | `manchester_small_particle_weight.csv` |
| 12 | `manchester_laser_humidity.R` | steps 1 to 3, `intermediate/mie_response.RData` (step 6), the shared set-up of step 7 | `manchester_laser_humidity.csv` |
| 13 | `manchester_attenuation_and_growth.R` | steps 1 to 3, `manchester_pa_weather.csv`, `intermediate/mie_response.RData` (step 6), the shared set-up of step 7 | `manchester_attenuation_and_growth.csv`. Needs `../R/refitted_rmse.R` |

An empty size bin in `smps_hourly.csv.gz`, `fidas_hourly.csv.gz` or `fidasall_hourly.csv.gz` was not measured in that hour. The upper limit of the SMPS changed between months, from 573 to 661 nm, and the FIDAS bins below 0.154 µm are missing in October 2022. Sums over the bins cover the measured range. The counter files for October and November 2022 hold some minutes twice, and each minute is counted once.

`06_compare_with_existing.R <new folder> <old folder>` compares two sets of the step 1 to 4 tables; it is a check, not part of the run.

Two files hold code that several steps share and are loaded with `source()`: `manchester_shared_main.R` (loaders, optics, response functions, daily averaging, scoring with months left out) and `manchester_shared_composition.R` (the same for the composition steps, plus the Mie response, diameter conversion and composition models).

`manchester_pa_weather.csv` (the PurpleAirs' own humidity and temperature) is made by step 1 of the London analysis (`../london/1_prepare_purpleair.R`) from the same Zenodo files. Step 10 skips the rows that need it if it is absent.

## Calibration intervals

`manchester_calibration_refitted.R` writes `manchester_calibration_refitted.csv`: the results of the calibration analysis (569 days) with intervals from 2,000 resamples of weeks, with all models fitted again in each. The paper uses these intervals. Those in `manchester_calibration_replication.csv` keep the predictions fixed.

`manchester_attenuation_and_growth.csv` has two intervals for every difference, from the same 2,000 resamples of weeks. In the columns ending in `_refit_lo` and `_refit_hi` all models are fitted again in every resample. The paper uses these. In those ending in `_fixed_lo` and `_fixed_hi` the predictions of the excluded months are kept, which makes the interval narrower.

## Checks

- The SMPS files give the number concentration as dN/dlogD, so the scripts divide each bin by 64 to get the number of particles in it. The diameters have 64.01 bins per decade. In the provider's NetCDF file for August 2022 (8,608 scans), the sum of the bins divided by 64 equals the total number concentration given in the same file (ratio 1.000). The London files hold counts per bin and are not divided.
- The whole analysis was run from the raw Zenodo and CEDA files on one computer in December 2026.

