# Reproduces the Manchester report. Run from this folder:
#   Rscript run_all.R                      uses the hourly and daily tables already in this folder
#   Rscript run_all.R <ZEN> <CEDA>         rebuilds those tables from the raw files first
# ZEN  = folder holding ref.csv and sens.csv from Zenodo record 10775692 (QUANT)
# CEDA = .../dap.ceda.ac.uk/badc/osca/data/manchester (OSCA archive: SMPS, FIDAS, ACSM, AE33, XACT, CPC folders)
# Needs R with data.table, ggplot2 and patchwork; ncdf4 as well when rebuilding from the CEDA files.
# The whole run takes roughly half an hour to an hour; the table of steps is in README.md.
a <- commandArgs(trailingOnly = TRUE); rs <- file.path(R.home("bin"), "Rscript"); t0 <- Sys.time()
step <- function(s, ...) { cat("\n=====", s, format(Sys.time(), "%H:%M:%S"), "\n"); if (system2(rs, c(s, ...)) != 0) stop(s, " failed") }
if (length(a) >= 1) step("01_quant_purpleair_tables.R", shQuote(a[1]), ".")
if (length(a) >= 2) for (s in c("02_ceda_hourly_sizes.R", "03_ceda_composition_daily.R", "04_ceda_counter_hourly.R")) step(s, shQuote(a[2]), ".")
# These five share their objects, so they run in one R session, in this order.
writeLines('for (f in c("manchester_main_tests.R", "manchester_ratio_and_simulation.R", "manchester_truncation_check.R", "manchester_added_checks.R", "manchester_figures.R")) { cat("\\n-----", f, "\\n"); source(f) }', ".run_main_group.R")
step(".run_main_group.R"); unlink(".run_main_group.R")
# Each of these is self-contained. Order matters: the composition script reads a file the follow-up script saves,
# and the ACSM script reads a file the composition script saves (both in the subfolder intermediate/).
for (s in c("manchester_followup_checks.R", "manchester_composition_and_instrument_checks.R", "manchester_acsm_sensitivity.R",
            "manchester_flags_counter_calibration.R", "manchester_calibration_refitted.R", "manchester_period_boundary.R", "manchester_small_particle_weight.R", "manchester_laser_humidity.R", "manchester_attenuation_and_growth.R")) step(s)
cat("\nAll steps finished in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
