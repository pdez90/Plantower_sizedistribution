# Optical response and calibration

Tests whether versions of the PMS5003 optical response that predict PurpleAir readings better also explain more measurement bias or give a better PM2.5 calibration, locally and after transfer. Exploratory.

- `plan.md`: plan and the reading of each outcome, written before scoring.
- The daily averages of PurpleAir and the reference are taken over the hours that have particle sizes, at every site. The plan used all valid hours of the day. This was changed on 27 December 2026, after the results were known, so that the readings and the sizes describe the same hours. The script also repeats the point estimates with all valid hours and checks that they reproduce the London tables.
- The midpoints now start at 0.05 um instead of 0.15 um, also changed on 27 December 2026 after the results were known.
- `optical_response_to_calibration.R`: the whole analysis in R (needs `data.table`; about 2 minutes on 4 cores).
- `results/local_results.csv`, `results/transfer_results.csv`: every value with its change from M1 and from the Figure 5-informed row and refitted 95% intervals. `results/midpoints_chosen.csv`, `results/midpoints_by_excluded_month.csv`: attenuation midpoints chosen from training data.

Run from the main folder, after the ASCENT stages and London:

    Rscript run_all.R optical_calibration

It reads `london/` (its inputs and tables, and `london/ascent_tables/`, which step 5 there makes) and `ascent_optics_composition/local_only/ascent_size_bins_518_days.csv.gz`, which the stage `optics` makes. The last two hold daily and hourly PurpleAir values and are not in the repository, so this analysis needs the PurpleAir data.

