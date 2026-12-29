# Figures S1 to S6 of the paper (version 7.9.2). Figures 1 to 5, S7 and S8 are drawn in figures_us_uk/. The input tables are copied here from this folder's own outputs.
# The axis of Figure S3 starts at -86, so that every interval is drawn.
for(l in c("en_US.UTF-8","C.UTF-8")) if(nzchar(suppressWarnings(Sys.setlocale("LC_ALL",l)))) break; M <- "ascent_purpleair/mechanism/primary_v3/output"; A <- "aim1_composition/output"
f <- c("R_analysis/pms5003_response.R",file.path(M,"04_versions_r2.csv"),file.path(A,c("connect_gains.csv","fu_C_paired_intervals.csv","fig_components.csv","fig4_panel_c.csv","fig_extra_simulations.csv")),"wu_boor/wu_boor_city_values.csv","R_analysis/jpl_diameter_scenarios.csv")
stopifnot(file.exists(f)); dir.create("figures",FALSE); stopifnot(file.copy(f,"figures",overwrite=TRUE))
v <- read.csv(file.path(M,"04_versions_r2.csv")); n <- v$days[match(c("Rubidoux","LookRock","SouthDeKalb"),v$site)]; cat("Days in the data for Figure S6B:",n,"; typed in the figure script: 311 218 261\n"); stopifnot(n==c(311,218,261))
setwd("figures"); source("figures_S1_to_S6.R",local=new.env())
## Figure S5 is drawn by figure5_check/3_figure.R in the stage figure5
stopifnot(file.copy("../figure5_check/output/figure_reproduction.png","figureS5.png",overwrite=TRUE))
