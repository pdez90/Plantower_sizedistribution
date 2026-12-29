# Where each table and figure of the paper comes from

The numbers are those of version 7.9.2 of the paper, "Particle size and composition help explain PurpleAir measurement bias but improve PM2.5 calibration inconsistently", 29 December 2026. Tables in the paper are rounded and laid out by hand from these files.

## Figures

| Figure | File | Script |
|:--|:--|:--|
| 1 | `figures_us_uk/figure1.png` | `figures_us_uk/figure_1_us_uk.R`, with tables made by `figure_1_us_uk_data.R` |
| 2, 3 | `figures_us_uk/figure2.png`, `figure3.png` | `figures_us_uk/figures_2_3_cross_site.R`. The values of Figure 3 are in `figure_3_values.csv` and `figure_3_changes.csv` |
| 4, 5 | `figures_us_uk/figure4.png`, `figure5.png` | `figures_us_uk/figures_4_5_S8.R` |
| S1, S2, S3, S4, S6 | `figures/figureS1.png` and so on | `figures/figures_S1_to_S6.R`, called by `R/60_figures.R` |
| S5 | `figures/figureS5.png` | `figure5_check/3_figure.R` |
| S7 | `figures_us_uk/figureS7.png` | `figures_us_uk/figure_S7_uk_sites.R` |
| S8 | `figures_us_uk/figureS8.png` | `figures_us_uk/figures_4_5_S8.R` |

## Tables

A script given as "the same" is `R/50_manuscript_tables.R`. Tables S3.2.1 to S7.6.1 hold published values, settings and counts that are quoted in the text of their sections.

| Table | Values | Script |
|:--|:--|:--|
| 1 | `manchester/manchester_day_counts.csv`, `common_model/common_days.csv`, `tables/si_qc.csv`, `figures_us_uk/instrument_ranges.csv` | several |
| 2 | No numbers (definitions of the models) |  |
| 3 | `figures_us_uk/refitted_intervals_bias_calibration.csv`, `tables/si_nested_models.csv`, `london/london_composition_models.csv` | `figures_us_uk/refitted_intervals.R` |
| 4 | `small_particle_response/results/recovery_test_all_places.csv`, `recovery_combined_errors.csv` | `small_particle_response/` |
| 5 | `optical_response_to_calibration/results/local_results.csv`, `transfer_results.csv`. The change from the default optical model is a difference between values of the first file | `optical_response_to_calibration/` |
| S1 | `tables/si_qc.csv` | `R/50_manuscript_tables.R` |
| S2 | `tables/si_rubmon.csv` | the same |
| S3 | `tables/si_monchoice.csv` | the same |
| S4 | `tables/si_hourly.csv` | the same |
| S5 | `tables/si_respfun.csv` | the same |
| S6 | `tables/si_referr.csv` | the same |
| S7 | `tables/si_misclass.csv` | the same |
| S8 | `tables/si_ascentsens.csv` | the same |
| S9 | `tables/si_shapes.csv` | the same |
| S10 | `tables/si_prob.csv` | the same |
| S11 | `tables/si_noise.csv` | the same |
| S12 | `tables/si_attenuation.csv` | the same |
| S13 | `tables/si_opticsvalues.csv` | the same |
| S14 | `tables/si_opticsdiff.csv` | the same |
| S15 | `tables/si_opticssens.csv` | the same |
| S16 | `tables/si_r2station.csv` | the same |
| S17 | `tables/si_insample.csv` | the same |
| S18 | `tables/si_flexbias.csv` | the same |
| S19 | `tables/si_transfer.csv` | the same |
| S20 | `tables/si_jploc.csv` | the same |
| S21 | `tables/si_flexsta.csv` | the same |
| S22 | `tables/si_simplelinear.csv` | the same |
| S23 | `tables/si_flexcal.csv` | the same |
| S24 | `tables/si_pair.csv` | the same |
| S25 | `tables/si_simplelinearcomp.csv` | the same |
| S26 | `tables/si_water.csv` | the same |
| S27 | `tables/si_watercomp.csv` | the same |
| S28 | `tables/si_decomp.csv` | the same |
| S29 | `tables/si_sizesim.csv` | the same |
| S30 | `tables/si_simlink.csv` | the same |
| S31 | Settings, typed in the script | `aim1_composition/paper_followups.R` |
| S32 | `tables/si_simvary.csv` | `R/50_manuscript_tables.R` |
| S33 | `tables/si_jplcut.csv` | the same |
| S34 | `tables/si_sems.csv` | the same |
| S35 | `tables/si_urban.csv` | the same |
| S36 | `tables/si_urbdens.csv` | the same |
| S37 | `tables/si_extrapurban.csv` | the same |
| S38 | `tables/si_extrapjpl.csv` | the same |
| S39 | `tables/si_calibext.csv` | the same |
| S40 | `tables/si_massclosure.csv` | the same |
| S41 | `tables/si_smps.csv` | the same |
| S42 | `tables/si_smpscal.csv` | the same |
| S43 | `tables/si_samehours.csv` | the same |
| S44 | `tables/si_agree.csv` | the same |
| S45 | Literature values, typed in the script | `ascent_optics_composition/scripts/optics.R` |
| S46, S47 | No results (definitions) |  |
| S48 | `tables/si_stations.csv` | `R/50_manuscript_tables.R` |
| S49 | `tables/si_decomposition.csv` | the same |
| S50 | `tables/si_simulations.csv` | the same |
| S51 | `tables/si_nested_models.csv` | the same |
| S52 | `tables/si_model_types.csv` | the same |
| S53 | `manchester/manchester_day_counts.csv`, `manchester_period_boundary.csv` | `manchester/` |
| S54 | `manchester/manchester_attenuation_strength.csv`, `manchester_volume_cutoffs.csv`, `manchester_followup_converted_diameters.csv` | `manchester/` |
| S55 | `manchester/manchester_counter_comparison_steps.csv` | `manchester/` |
| S56 | `common_model/common_local.csv` | `common_model/common_model.R` |
| S57 | `common_model/common_transfer.csv` | `common_model/common_model.R` |
| S58 | `common_model/common_transfer_pairs.csv` | `common_model/transfer_pairs.R` |
| S59 | `manchester/manchester_period_boundary.csv` | `manchester/manchester_period_boundary.R` |
| S60 | `table_mountain/output/purpleair_predictors.csv` | `table_mountain/table_mountain_analysis.R` |
| S61 | `manchester/manchester_attenuation_strength.csv`, `manchester_attenuation_and_growth.csv`, `manchester_period_boundary.csv` | `manchester/` |
| S62 | `manchester/manchester_small_particle_weight.csv` | `manchester/manchester_small_particle_weight.R` |
| S63 | `small_particle_response/results/midpoint_ranges.csv` | `small_particle_response/` |
| S64 | `small_particle_response/results/recovery_combined_errors.csv`, `recovery_test_all_places.csv` | `small_particle_response/` |
| S65 | Ranges from the literature and `small_particle_response/results/table_mountain_diameter_factor.csv` | `small_particle_response/` |
| S66 | `small_particle_response/results/dry_gain_by_category.csv` | `small_particle_response/7_dry_conditions.R` |
| S67 | `manchester/manchester_composition_models.csv` | `manchester/` |
| S68 | `detection_humidity/model_C_minus_A.csv` | `detection_humidity/detection_humidity_ascent.R` |
| S69 | `manchester/manchester_laser_humidity.csv` | `manchester/` |
| S70 | `manchester/manchester_attenuation_and_growth.csv`, `london/london_attenuation_and_water_uptake.csv`, `detection_humidity/two_by_two_values.csv` | `manchester/`, `london/7_attenuation_and_water_uptake.R`, `detection_humidity/attenuation_by_water_ascent.R` |
| S71 | The differences in the files of Table S70 and `detection_humidity/two_by_two_differences.csv`, collected in `figures_us_uk/figure_5B_values.csv` | `figures_us_uk/figures_4_5_S8.R` |
| S72 | `manchester/manchester_calibration_refitted.csv` | `manchester/manchester_calibration_refitted.R` |
| S73 | `london/london_composition_models.csv` | `london/4_london_composition_calibration.R` |
| S74 | `london/london_transfer.csv`, `ascent_to_uk.csv` | `london/6_ascent_to_uk_and_attenuation.R` |
| S75 | Days of each sample: `manchester/manchester_day_counts.csv`, `common_model/common_days.csv`, `tables/si_qc.csv`, `london/london_complete_days.csv`, `robustness_checks/results/E1_retained_excluded.csv` | several |
| S76 | `ascent_purpleair/output/rh_sensors_left_out.csv`, `rh_sensor_check.csv`, `robustness_checks/results/lookups.txt`, `la_casa_humidity_rule.csv` | `ascent_purpleair/scripts/rh_sensor_fix.R`, `robustness_checks/7_lookups.R`, `8_la_casa_humidity.R` |
| S77 | `robustness_checks/results/lookups.txt`. Names of the instruments are from the EPA table of method codes | `robustness_checks/7_lookups.R` |
| S78 | `optical_response_to_calibration/results/local_results.csv`, `transfer_results.csv`, columns `change_from_A`, `A_lo` and `A_hi` | `optical_response_to_calibration/` |
| S79 | `robustness_checks/results/C_blocks_buffers.csv` | `robustness_checks/2_blocks_buffers.R` |
| S80 | `robustness_checks/results/A_inside_outside.csv`, rows "five stations" and "maha_purpleair" | `robustness_checks/3_distance.R` |
| S81 | `robustness_checks/results/B_error_measures.csv` | `robustness_checks/4_error_measures.R` |
| S82 | `robustness_checks/results/E2_removed.csv`, `E2_months.csv`, `E2_with_without_rule.csv`, and for Denver La Casa `lookups.txt` | `robustness_checks/6_retained_excluded.R`, `7_lookups.R` |

## Sections with numbers that are not in a table

| Section | Values | Script |
|:--|:--|:--|
| S19.1 | `figures_us_uk/panel_b.csv`, `panel_c.csv`, `panel_d.csv` | `figures_us_uk/figure_1_us_uk_data.R` |
| S19.2 | `figures_us_uk/refitted_intervals_bias_calibration.csv` | `figures_us_uk/refitted_intervals.R` |
| S19.3 | `aim1_composition/output/transfer_refitted_intervals.csv` | `aim1_composition/transfer_refitted_intervals.R` |
| S21.1 | `robustness_checks/results/C_blocks_buffers.csv`, `C_transfer_blocks.csv` | `robustness_checks/2_blocks_buffers.R` |
| S21.2 | `robustness_checks/results/A_inside_outside.csv`, `A_single_ranges.csv` | `robustness_checks/3_distance.R` |
| S21.3 | `robustness_checks/results/B_error_measures.csv`, `B_error_by_level.csv` | `robustness_checks/4_error_measures.R` |
| S21.4 | `robustness_checks/results/D_manchester_weather.csv` | `robustness_checks/5_manchester_weather.R` |
| S21.5 | `robustness_checks/results/E1_retained_excluded.csv` | `robustness_checks/6_retained_excluded.R` |
