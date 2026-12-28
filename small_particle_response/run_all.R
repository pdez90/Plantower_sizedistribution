# Runs every step: Rscript run_all.R <London folder> <Manchester report folder> <ASCENT hourly_bins.rds> <ASCENT connect_days.csv> <Table Mountain folder> <work folder> <results folder>
# About 6 minutes on 4 cores. Needs R with data.table and ggplot2 (Linux or macOS). Set OPENBLAS_NUM_THREADS=1 so that parallel runs do not compete.
a <- commandArgs(TRUE); here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))); W <- a[6]; O <- a[7]; for (d in c(W, O)) dir.create(d, showWarnings = FALSE, recursive = TRUE); Z <- file.path(W, "sites.rds")
go <- function(f, ...) { cat("\n#####", f, "\n"); if (system2(file.path(R.home("bin"), "Rscript"), shQuote(c(file.path(here, f), ...)))) stop(f, " failed") }
go("1_prepare_sites.R", a[1:5], Z); go("2_threshold_curves.R", Z, O); go("3_recovery_test.R", Z, O); go("4_checks.R", Z, a[2], O); go("5_figures.R", O)
# Step 6 needs the hourly table of the 518 days, which holds PurpleAir values and is not shared: run it only where the file is present
f <- file.path(here, "../ascent_optics_composition/local_only/ascent_size_bins_518_days.csv.gz"); if (file.exists(f)) go("6_ascent_518_days.R", f, Z, O) else cat("Step 6 is left out: ascent_optics_composition/local_only/ascent_size_bins_518_days.csv.gz is missing (made by the stage optics)\n")
go("7_dry_conditions.R", Z, O); go("8_recovery_combined_errors.R", Z, O); go("9_shared_response.R", Z, O); go("10_figure_dry_hours_and_recovery.R", O)
