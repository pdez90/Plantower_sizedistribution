# Particle size, composition and the bias of PurpleAir PM2.5 sensors

R code, summary data and results for a study of how particle size and composition affect the PM2.5 reported by PurpleAir monitors (Plantower PMS5003 sensors). It uses five stations of the ASCENT network, one site at NASA JPL, published urban size distributions, Table Mountain in Colorado, London and Manchester.

All analyses are in R. One command runs them in order:

    Rscript run_all.R

To repeat only the tables and figures from the summary data in this repository, which needs no download:

    Rscript run_all.R tables

## Packages

The analyses were run with R 4.5.0. Install the packages with:

```r
# enough for the tables, the figures, Manchester, London, Table Mountain and the published urban size distributions
install.packages(c("data.table", "ggplot2", "patchwork", "scales", "jsonlite", "ncdf4"))
# also needed for the ASCENT and JPL stages
install.packages(c("arrow", "DBI", "duckdb", "curl", "mgcv", "nnls", "openxlsx", "png", "jpeg", "ragg"))
# only for the website
install.packages(c("shiny", "bslib"))
```

`package_versions.csv` and `r_version.txt` hold the versions used for the paper. The stage `setup` writes the versions on your computer to `package_versions_this_computer.csv` and `r_version_this_computer.txt`, and lists the differences.

## Run time

A full run takes about 1.5 to 2.5 hours on a 16-core computer, depending on what else is running. `Rscript run_all.R from=v3` restarts at a stage. If an input of a stage is missing, `run_all.R` names the file and the stage or data source it comes from, and either stops before running anything or says which stages it leaves out. Each script runs in its own clean R session, and the run stops at the first failure.

Some slow steps save their result and use it again later. A saved file is used only if its inputs, the code that makes it and the file itself are unchanged since it was written (`ascent_purpleair/scripts/cached.R`). Otherwise it is made again.

## What can be rerun

| Part | With this repository | With public downloads | Needs data that are not public |
|:--|:--|:--|:--|
| Tables and figures from the summary data (`tables`) | Yes, except Table S48, which is kept as released | | |
| Published urban size distributions (`wu_boor`) | Yes | | |
| Table Mountain (`tm`) | | Yes, `table_mountain/00_get_data.R` | |
| Manchester (`manchester`) | Yes, from the hourly and daily tables | Yes, with the QUANT files (Zenodo) and the CEDA files (free account) | |
| London (`london`), steps 1 to 4, 7 and 8 | | Yes, `london/run_all_london.R` fetches the Zenodo files | Steps 5 and 6 need the ASCENT stages |
| ASCENT stations (`ascent`, `comp1`, `original`, `median`, `v3`, `comp2`, `optics`, `detection_humidity`) | | ASCENT and EPA files | PurpleAir hourly data and the sensor key. Some steps also use the JPL files |
| The same physical model at every site (`common_model`), response to small particles (`small_particles`), optical response and calibration (`optical_calibration`), exploratory checks (`robustness`) | | | Need the ASCENT stages |
| Figures 1 to 5, S7 and S8 (`figures_us_uk`) | Yes, from the summary tables | | The US part of the Figure 1 tables needs the ASCENT stages |
| JPL (`jpl`, `limit`) and parts of `comp1`, `comp2`, `figure5`, `versions` | | The SPARTAN filter file alone, which is not enough | JPL instrument files |

Results that others cannot repeat, because they need the JPL instrument files: Tables S20, S33, S34 and S38, the JPL rows of Tables S7 and S19, the JPL points of Figure 3, Figure S4A and Section S3.5. The repository holds their summary values only (means, medians, scores and intervals), and no hourly or daily value measured at JPL.

The paper calls the main response function of the PMS5003 the default optical model. It is based on Figure 5 of Ouimette et al. (2024), and older notes and some file columns call it the Figure 5 model.

## Stages

| Stage | What it does | Folder |
|:--|:--|:--|
| setup | Links the raw data, records file sizes, MD5 sums and package versions | `00_setup.R` |
| tests | Checks the light-scattering function in every script against independent values, the refitted intervals against ordinary least squares, how missing size bins and repeated records are read, and when a saved file may be used again | `tests/` |
| wu_boor | Published urban size distributions | `wu_boor/` |
| jpl | JPL: daily files, size range, diameters, comparison of size instruments, filter composition | `R/01`, `R_analysis/` |
| ascent | PurpleAir, EPA and ASCENT files to one hourly table. Leaves out failed humidity sensors (`ascent_purpleair/rh_sensor_plan.md`) | `ascent_purpleair/scripts/` |
| comp1 | Composition: transfer between stations, link between size and composition | `aim1_composition/` |
| original | Size analysis with the one designated monitor per station | `ascent_purpleair/mechanism/scripts/` |
| median | The same with the median of all valid monitors | `ascent_purpleair/mechanism/median_rule/` |
| v3 | The same without Rubidoux, 18-30 July 2024. **Primary results** | `ascent_purpleair/mechanism/primary_v3/` |
| comp2 | Simulations, flexible models, water uptake, simple calibrations, the effect of the humidity correction, and other sensitivity tests | `aim1_composition/` |
| optics | Optical model with composition, water uptake and attenuation of small particles | `ascent_optics_composition/` |
| detection_humidity | Water uptake with the humidity where the PMS5003 detects particles, alone and combined with the attenuation of small particles (exploratory) | `detection_humidity/` |
| limit | Test of the 0.30 µm detection limit with particle counts | `detection_limit_check/` |
| figure5 | Response function against the published curves of Ouimette et al. (2024) | `figure5_check/` |
| tm | Calculated against measured scattering at Table Mountain | `table_mountain/` |
| manchester | Manchester Air Quality Supersite | `manchester/`, see `manchester/README.md` |
| london | London Honor Oak Park, and calibration carried between London, Manchester and ASCENT | `london/`, see `london/README_london.md` |
| common_model | The same model of the PMS5003 response fitted at Manchester, London and four ASCENT stations, and carried between them | `common_model/`, see `common_model/results_common_model.md` |
| small_particles | Diameter at which the effective response to small particles falls by half, how well these data can recover it with realistic sizing errors, and the same test in dry hours | `small_particle_response/` |
| optical_calibration | Whether optical responses that predict PurpleAir readings better also explain more of the bias or give a better calibration | `optical_response_to_calibration/` |
| robustness | Exploratory checks of Section S21: longer resampling blocks, days outside the development data, signed error and RMSE, weather source at Manchester, retained days, screening of size data and humidity | `robustness_checks/` |
| versions | PMS5003 version of each monitor, inferred from its particle counts | `sensor_versions/` |
| figures_us_uk | Figures 1 to 5, S7 and S8. `refitted_intervals.R` collects the intervals of models M1 to M4 at every site | `figures_us_uk/` |
| tables | Values of most tables of the Supporting Information (`tables/`) and Figures S1 to S6 (`figures/`) | `R/50`, `R/60` |

`PAPER_NUMBERS.md` lists the file and the script behind every table and figure of the paper (version 7.9.2).

Code that several scripts use is in its own file, which each script loads with `source()`. `R/refitted_rmse.R` gives the intervals in which all models are fitted again in every resample. In `aim1_composition/` these are `composition_data.R`, `matched_days.R`, `held_out_months.R`, `flexible_models_functions.R`, `flexible_models_setup.R`, `paper_setup.R`, `simulation.R` and `explain_calibrate_figure.R`. The first line of each shared file says which scripts use it.

Plans written before the results were known are in `ascent_purpleair/mechanism/analysis_plan.md`, `ascent_optics_composition/plan.md`, `detection_limit_check/plan.md`, `figure5_check/plan_ambient_check.md`, `detection_humidity/plan.md`, `detection_humidity/plan_two_by_two.md`, `ascent_purpleair/rh_sensor_plan.md`, `ascent_purpleair/humidity_scenarios_plan.md`, `common_model/plan_common_model.md`, `small_particle_response/plan.md`, `optical_response_to_calibration/plan.md`, `robustness_checks/plan.md` and `table_mountain/plan.md`.

## Website

`shiny-app/` holds the website of the study, written in R with Shiny. Its tables hold summaries only. To run it, install the packages listed in `shiny-app/README.md` and run `shiny::runApp("shiny-app")` from the main folder. `shiny-app/tools/make_data.R` makes its tables from the results in this repository.

## Data

`config.R` sets where the raw data are. It is the only file to edit on another computer. The folder `data/` next to the repository is the default.

| Data | Source and terms | In this repository |
|:--|:--|:--|
| ASCENT Level 2 (size distributions, composition, elements, black carbon) | NSF NCAR GDEX, datasets d389501 to d389504, CC BY 4.0 | Addresses, sizes and MD5 sums in `data_sources/ascent_files.csv`. `ascent_purpleair/scripts/04b_download_ascent_sequential.R` downloads them |
| EPA AirData, hourly, 2022-2025 | US EPA, https://aqs.epa.gov/aqsweb/airdata/download_files.html | Addresses, sizes and MD5 sums in `data_sources/epa_files.csv`. `Rscript ascent_purpleair/scripts/04_download.R epa` downloads them |
| London and Manchester | QUANT (Zenodo 10775692, CC BY 4.0), UK-AIR and CEDA (Open Government Licence v3) | Saved UK-AIR tables, hourly and daily tables, results |
| Table Mountain | Ouimette et al. (2022), Zenodo 5764982, CC BY 4.0 | `Rscript table_mountain/00_get_data.R`, run from the main folder, downloads the files to the folder named in `config.R` and checks the MD5 sums. Then run `Rscript run_all.R setup tm`. Daily values are in `table_mountain/output/` |
| Urban size distributions | Supplement of Wu and Boor (2021), Atmos. Chem. Phys., CC BY 4.0 | Text of the tables, `wu_boor/wu_boor_tables_text.txt` |
| SPARTAN, Pasadena, version 3.1.4 | SPARTAN network (https://www.spartan-network.org), CC BY 4.0. The filters were collected at JPL | Not included, because it holds daily values. Its name, size and MD5 sum are in `data_sources/spartan_file.csv`. Put the file in `aim1_composition/spartan/` |
| Curves of Ouimette et al. (2024) | Traced from the published figures. The figures belong to the publisher | Traced values only |
| PurpleAir hourly data | PurpleAir. The terms of service do not allow the data to be passed on | Not included. Request them from PurpleAir (https://api.purpleair.com). `ascent_purpleair/scripts/01_extract_parquet_5km.R` shows the columns that are needed |
| JPL instrument files | NASA JPL, not public | File names, sizes and MD5 sums in `data_sources/jpl_files_not_public.csv` |

Full citations are in `DATA_SOURCES.md`.

EPA and ASCENT revise their files, so a later download may not match the MD5 sums.

PurpleAir monitors are named by codes (M001 and so on). `sensor_key.R` turns a code into a sensor number with a file that is not public.

## Humidity of the PurpleAir monitors

Some PurpleAir humidity sensors drifted until they read 99 to 100% in dry air. `ascent_purpleair/scripts/rh_sensor_fix.R` leaves out a sensor from its first failing month. At Look Rock, where one of the two sensors failed and the other covers too few days, the humidity is calculated from the outdoor dew point and the temperature in the housing. The reported values stay in the column `pa_rh_reported`. `ascent_purpleair/output/humidity_factorial.csv` compares calibration with reported and corrected humidity. London and Manchester have their own checks in `london/`. `robustness_checks/8_la_casa_humidity.R` applies the same rule at Denver La Casa, where no sensor fails.

## Rebuilding the hourly size file

The small-particle analysis reads one file with the ASCENT size bins of 518 station-days, `ascent_size_bins_518_days.csv.gz`. It holds hourly PurpleAir values, so it is not in the repository. To make it, get the ASCENT, EPA and PurpleAir files listed above, set the folders in `config.R`, and run `Rscript run_all.R` up to the stage `optics`. The last script of that stage, `ascent_optics_composition/scripts/09_export_size_bins.R`, writes the file to `ascent_optics_composition/local_only/`. The bin edges are in `ascent_optics_composition/output/ascent_size_bin_edges.csv`.

## Reproducibility

- Every script that draws random numbers sets its own seed.
- Parallel simulations repeat exactly only with the same number of cores, so this is fixed in the scripts at 14 (6 in `wu_boor_extrapolation.R`). A computer with fewer cores gives the same results more slowly.
- **Two kinds of interval.** Tables that compare models by their error in excluded months give both. In columns ending `_refit_lo` and `_refit_hi` every model is fitted again in each of 2,000 resamples of weeks. The paper uses these. In columns ending `_fixed_lo` and `_fixed_hi` the predictions of the excluded months are kept and only the weeks are resampled. They are narrower, because they leave out the uncertainty of the fitted coefficients. Figure S1 (A to D) and Table S18 use 1,000 and 500 resamples, because their models take longer to fit. Table S18 has the narrower intervals in its last three columns.
- `run_all.R` fixes the text and sorting convention, so results do not depend on the language settings of the computer. It needs the UTF-8 setting `en_US.UTF-8` or, where that is missing, `C.UTF-8`.
- The tables in `small_particle_response/results/` were made on macOS. On Linux the estimates are the same. The limits of the intervals can differ slightly, because the resampling draws differ between systems. In `dry_share_of_attenuation_removed.csv` some single-site intervals are very wide. The row for Look Rock at 75% humidity and a hygroscopicity (kappa) of 0.35 is unstable, and it widens the interval of "All (5 places)" in the same case. These two should not be quoted.
- The London and common-model tables were made from a copy of the Manchester tables with fewer digits. A rerun from `manchester/` gives the same results after rounding: the differences are about 0.00001 or less.
- One value of Table S37 (`tables/si_extrapurban.csv`, method B2) differs in the last digit: -0.7 on macOS, as in the paper, and -0.8 on Linux (-0.747 and -0.754 in `wu_boor/`). The interval is the same.
- Lettering in the figures depends on the fonts of the computer.

## What cannot be repeated from the raw data

1. Seven detection efficiencies were read by eye from Figure 5 of Ouimette et al. (2024). They are typed in the scripts, and the primary response function depends on them. The stage `figure5` compares the function with the traced curve.
2. The curves in `K1_digitised.csv` were traced earlier. They only check the response function.
3. The text of the Wu and Boor supplement was extracted from the PDF before this pipeline was written.

## Licence

The code is under the MIT licence (`LICENSE`), copyright Priyanka deSouza, 2026. The MIT licence covers the code only. The data, and the tables derived from them, keep the terms of their providers: CC BY 4.0 for QUANT, ASCENT, SPARTAN, Table Mountain and Wu and Boor, the Open Government Licence v3 for CEDA and UK-AIR, and the others as listed in `DATA_SOURCES.md`.
