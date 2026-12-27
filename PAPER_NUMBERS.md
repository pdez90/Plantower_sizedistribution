# Where each table and figure of the paper comes from

The numbers are those of version 6.6.3 of the paper, "Particle size and composition explain variation in PurpleAir measurements but have limited benefits for PM2.5 calibration", 27 December 2026. Tables in the paper are rounded and laid out by hand from these files.

## Figures

| Figure | File | Script |
|:--|:--|:--|
| 1 | `figures_us_uk/figure1.png` | `figures_us_uk/figure_1_us_uk.R`, with tables made by `figure_1_us_uk_data.R` |
| 2, 3, 4 | `figures_us_uk/figure2.png`, `figure3.png`, `figure4.png` | `figures_us_uk/figures_2_3_4.R` |
| 5, 6 | `figures_us_uk/figure5.png`, `figure6.png` | `figures_us_uk/figures_5_6_cross_site.R` |
| S1, S2, S3, S4, S6 | `figures/figureS1.png` and so on | `figures/figures_S1_to_S6.R`, called by `R/60_figures.R` |
| S5 | `figures/figureS5.png` | `figure5_check/3_figure.R` |
| S7 | `figures_us_uk/figureS7.png` | `figures_us_uk/figure_S7_uk_sites.R` |

Other images, such as those in `manchester/` and `small_particle_response/results/`, are working figures with their own numbers.

## Tables

A script given as "the same" is `R/50_manuscript_tables.R`. Tables S3.2.1 to S7.6.1 hold published values, settings and counts that are quoted in the text of their sections.

| Table | Values | Script |
|:--|:--|:--|
| 1 | `manchester/manchester_day_counts.csv`, `common_model/common_days.csv`, `tables/si_qc.csv`, `figures_us_uk/instrument_ranges.csv` | several |
| 2 | No numbers (definitions of the models) |  |
| 3 | `common_model/common_local.csv` | `common_model/common_model.R` |
| 4 | `small_particle_response/results/recovery_test_all_places.csv`, `recovery_combined_errors.csv` | `small_particle_response/` |
| 5 | `figures_us_uk/refitted_intervals_bias_calibration.csv`, `tables/si_nested_models.csv`, `london/london_composition_models.csv` | `figures_us_uk/refitted_intervals.R` |
| 6 | `optical_response_to_calibration/results/local_results.csv`, `transfer_results.csv` | `optical_response_to_calibration/` |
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
| S71 | The differences in the files of Table S70 and `detection_humidity/two_by_two_differences.csv`, collected in `figures_us_uk/figure_4B_values.csv` | `figures_us_uk/figures_2_3_4.R` |
| S72 | `manchester/manchester_calibration_refitted.csv` | `manchester/manchester_calibration_refitted.R` |
| S73 | `london/london_composition_models.csv` | `london/4_london_composition_calibration.R` |
| S74 | `london/london_transfer.csv`, `ascent_to_uk.csv` | `london/6_ascent_to_uk_and_attenuation.R` |
