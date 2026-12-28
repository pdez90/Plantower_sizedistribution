# London Honor Oak Park analysis

Run everything with one command from this folder:

    Rscript run_all_london.R

It needs R with `data.table`, and takes about six minutes once the files are downloaded. The first run downloads two QUANT files (504 MB) from Zenodo record 10775692 into `raw/` and checks them against Zenodo's checksums. The log is `london_test_log.txt`.

**Intervals.** `london_attenuation_and_water_uptake.csv` has both kinds: columns ending `_refit_lo` and `_refit_hi` have every model fitted again in each resample of weeks, and the paper uses these; those ending `_fixed_lo` and `_fixed_hi` keep the predictions of the excluded months. In `london_composition_models.csv`, `london_sulfate_check.csv`, `humidity_quality.csv` and `humidity_two_by_two.csv`, the columns ending `_lo` and `_hi` (or `lo`, `hi`) are 95% intervals from 2,000 resamples of weeks in which every model is fitted again with months left out, as for the ASCENT stations. The columns ending `_fixed` keep the predictions of the full data and resample only the days; they are narrower and are kept for comparison only. The EPA correction has fixed coefficients, so both kinds are the same for it. The transfer tables have always refitted.

| Step | Script | Needs | Makes |
|---|---|---|---|
| 1 | `1_prepare_purpleair.R` | QUANT sensor and reference files | `london_hourly_air.csv`, `london_complete_days.csv`, `manchester_pa_weather.csv` |
| 2 | `2_prepare_uk_air.R` | `raw/uk_air_tables_as_served.tar` | `uk_air_smps_15min.csv.gz`, `uk_air_hourly.csv.gz` |
| 3 | `3_london_test.R` | steps 1 and 2, Manchester tables | `london_main_results.csv`, `london_checks.csv`, `london_ratio_results.csv`, `london_smps_drift_by_month.csv`, daily tables |
| 4 | `4_london_composition_calibration.R` | step 3, Manchester tables | `london_composition_*.csv`, `london_transfer.csv` |
| 5 | `5_prepare_ascent.R` | `ascent_tables/ascent_daily.csv`, or the main pipeline | the ASCENT station-days, with sizes limited to 0.0166 to 0.604 µm |
| 6 | `6_ascent_to_uk_and_attenuation.R` | steps 3 to 5 | `ascent_to_uk.csv`, `ascent_station_left_out.csv`, `small_particle_weight.csv`, `london_sulfate_check*.csv`, `london_epa_humidity_fault.csv` |
| 7 | `7_attenuation_and_water_uptake.R` | steps 3 and 4 | `london_attenuation_and_water_uptake.csv` |
| 8 | `8_humidity_quality.R` | steps 3 and 4 | `humidity_quality.csv`, `humidity_two_by_two.csv`, `humidity_quality_later_fault.csv` |
| Check | `npl_figure17_check.R`, run separately after step 2 | step 2 | `npl_figure17_check.csv` |

## Raw UK-AIR file (saved by hand)

`raw/uk_air_tables_as_served.tar` holds 25 compressed HTML files, one per month from March 2020 to March 2022. Each has the three data tables exactly as UK-AIR sent them on 26 December 2026. The rest of each web page was left out.

To get the same tables again:

1. Open https://uk-air.defra.gov.uk/data/data_selector and choose **Search Hourly Networks**. The daily search does not list the size data.
2. Data type: Measured Data. Site: London Honor Oak Park. Output: Data to Screen.
3. Pollutants: PM2.5 (Hourly measured), Modelled Temperature, Total Number Concentration (CPC), all "Particle Count ... nm" entries from 16.6 to 604.3, and the PM2.5 ammonium, nitrate, sulphate and organic carbon aerosols.
4. Dates: one calendar month at a time. Longer requests are refused on screen and need an email address.
5. Save the three tables, in page order, as `uk_air_YYYY-MM.html.gz`, and put the 25 files in the tar file.

The network's data can be revised, so a later download may differ slightly.

## Tables from the other analyses

- **Manchester:** `hourly_air.csv`, `smps_hourly.csv.gz` and `manchester_composition_daily.csv`. The scripts read them from `../manchester/`. Set `MANCHESTER_TABLES` to use another folder.
- **ASCENT:** steps 5 and 6 need `ascent_tables/ascent_daily.csv` (corrected humidity) and `ascent_tables/ascent_daily_first_humidity.csv` (humidity as reported). Step 5 makes both from outputs of the main pipeline. They hold daily PurpleAir values, so they are not in the repository. Without the main pipeline, `run_all_london.R` leaves out steps 5 and 6, and their results stay as released.

## Notes on the data

- **Weather:** humidity and temperature come from PurpleAir PA5 alone, and the analysis ends on 31 December 2021. The other two humidity sensors read 100% for much of the time from June 2021 (PA2) and August 2021 (PA9), and PA5 does from January 2022. PM2.5 is still the median of the three monitors. The first version used the median humidity of the three, through March 2022. `LONDON_WEATHER=median Rscript run_all_london.R` repeats it. `london_attenuation_and_water_uptake_first_weather.csv` is step 7 from that version, with fixed intervals only.
- **Manchester weather:** the median of the PurpleAirs without PA3, and without the humidity of PA5 and PA9 from July 2022. PA3's temperature averaged up to 17 °C above the outdoor sensor in some months, and its humidity followed the outdoor sensor poorly. `MANCHESTER_WEATHER=all` repeats the first version. `manchester_weather_old_new.csv` lists the results before and after.
- Step 8's independent weather is the AQMesh unit AQM389 in London (from QUANT, another low-cost instrument) and the station's outdoor sensor in Manchester.
- Step 7 uses the dew point from PA5, an outdoor temperature 2.7 °C below the housing (Malings et al. 2020), and air at the laser 4.8 °C warmer than outdoors (Ouimette 2026).
- UK-AIR times are the end of the hour (GMT). QUANT times are the start of the hour. Step 3 checks this against the reference PM2.5.
- SMPS values are whole-number counts per size bin. Values shown as `<0` are set to 0, and blanks are missing. NPL reports a Nafion drier on this SMPS. It gives no humidity for the sample.
- "Organic Carbon - PM2.5" in the hourly data is organic mass from the aerosol mass spectrometer (ACSM). Its monthly means match the "Organics mass concentration" in NPL Report ENV 43 (Figure 17), except in January and February 2021, when all species in UK-AIR are about twice the report's values. No carbon-to-mass factor is applied.
- UK-AIR sulfate from March 2021 is about 0.62 of the values in the same report. Step 6 tests the effect.

## Sources and licences

- QUANT: Diez et al., Zenodo, https://doi.org/10.5281/zenodo.10775692, CC BY 4.0.
- UK-AIR: © Crown 2026 copyright Defra via uk-air.defra.gov.uk, licenced under the Open Government Licence (OGL).
- Manchester particle sizes and composition: NERC EDS Centre for Environmental Data Analysis (CEDA), Open Government Licence v3. NERC and OSCA are acknowledged as the data provider. The tables in `../manchester/` are derived from these data and are not the provider's product. Citations are in `DATA_SOURCES.md` in the main folder.
