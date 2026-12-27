# Do the PurpleAir and the outdoor regulatory monitor give the same dew point? Hourly values, hours with both (added after the main result was seen).
# Rscript dew_point_check.R <main pipeline folder> <output folder>
a <- commandArgs(TRUE); suppressPackageStartupMessages(library(data.table)); z <- readRDS(file.path(a[1],"ascent_optics_composition/local_only/hours.rds"))$z
dp <- function(rh,t) { g <- log(pmax(rh,.01))+17.625*t/(243.04+t); 243.04*g/(17.625-g) }; z <- z[site%in%c("Rubidoux","LookRock","SouthDeKalb")]
r <- z[,{ k <- !is.na(rh_in)&!is.na(tc_in)&!is.na(rh_out)&!is.na(tc_out); d <- dp(rh_in,tc_in)-dp(rh_out,tc_out); .(hours=.N,without_outdoor=mean(!k),housing_minus_outdoor_temp=mean((tc_in-tc_out)[k]),housing_minus_outdoor_rh_points=100*mean((rh_in-rh_out)[k]),dew_point_difference_mean=mean(d[k]),dew_point_difference_sd=sd(d[k]),dew_point_correlation=cor(dp(rh_in,tc_in)[k],dp(rh_out,tc_out)[k])) },by=site]
r[,(2:8):=lapply(.SD,round,3),.SDcols=2:8]; fwrite(r,file.path(a[2],"dew_point_check.csv")); print(r)
