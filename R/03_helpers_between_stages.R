# 03_helpers_between_stages.R <step>: file handovers that were done by hand in the first analysis. No calculation.
a <- commandArgs(TRUE)[1]; M <- "ascent_purpleair/mechanism"; cp <- function(f,from,to) stopifnot(file.copy(file.path(M,from,f),file.path(M,to,f),overwrite=TRUE))
if(a=="to_median") cp(c("K1_digitised.csv","K1_figure5_errors.csv","K3_daily_size_bins.rds","K3_size_bins_all_hours.rds","smps_all_hours_R.rds"),"output","median_rule/output")
if(a=="to_v3") cp(c("K1_digitised.csv","K1_figure5_errors.csv"),"median_rule/output","primary_v3/output")
if(a%in%c("P_median","P_v3")) { d <- if(a=="P_median") "median_rule/output" else "primary_v3/output"; cp(c("hourly_bins.rds","J_sensor_noise.csv"),d,file.path(d,"P_corrected_work")) }
if(a=="no_near_zero") {      # the two Rubidoux monitors that read near zero (codes K07 and K08). Their numbers come from the local key, not from this code
  k <- read.csv(file.path(M,"local_only/M2_monitor_key_DO_NOT_SHARE.csv"),colClasses="character"); s <- k$station[k$code%in%c("K07","K08")]; stopifnot(length(s)==2)
  Sys.setenv(DROP_MONITORS=paste(s,collapse=","),SUFFIX="_no_near_zero"); source(file.path(M,"median_rule/scripts/01_prep.R"),local=new.env()) }
cat("done",commandArgs(TRUE)[1],"\n")
