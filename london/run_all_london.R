# Repeats the whole London analysis from the raw files:   Rscript run_all_london.R
# Needs R with data.table, about 1 GB of disk and an internet connection the first time.
#   raw/QUANT_*.csv                     downloaded here from Zenodo record 10775692 if missing (504 MB), then checked
#   raw/uk_air_tables_as_served.tar     saved by hand from UK-AIR; README_london.md says how
#   MANCHESTER folder                   hourly_air.csv, smps_hourly.csv.gz and manchester_composition_daily.csv from ../manchester
a<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)); if(length(a)) setwd(dirname(normalizePath(a[1])))
RAW<-Sys.getenv("LONDON_RAW","raw"); MANCHESTER<-Sys.getenv("MANCHESTER_TABLES","../manchester")
dir.create(RAW,showWarnings=FALSE); options(timeout=3600)
sums<-c(QUANT_SensorSystems_hourly.csv="7f8665948c58014f4dde1122d5f438e6",QUANT_Reference_hourly.csv="51df9e9632f21e5a8fcbed11662cab45")
for(f in names(sums)){p<-file.path(RAW,f); if(!file.exists(p)) download.file(paste0("https://zenodo.org/api/records/10775692/files/",f,"/content"),p,mode="wb")
  if(unname(tools::md5sum(p))!=sums[[f]]) stop(f," does not match the Zenodo checksum; delete it and run again")}
need<-c(file.path(RAW,"uk_air_tables_as_served.tar"),file.path(MANCHESTER,c("hourly_air.csv","smps_hourly.csv.gz","manchester_composition_daily.csv"))); if(any(!file.exists(need))) stop("missing: ",paste(need[!file.exists(need)],collapse=", "))
con<-file("london_test_log.txt","w"); sink(con,split=TRUE)
S<-c("1_prepare_purpleair.R","2_prepare_uk_air.R","3_london_test.R","4_london_composition_calibration.R"); up<-file.exists("../aim1_composition/output/connect_days.csv","../ascent_purpleair/mechanism/primary_v3/output/K3_size_bins_all_hours.rds")
if(!nzchar(Sys.getenv("ASCENT_PIPELINE"))&&all(up)) Sys.setenv(ASCENT_PIPELINE="..") # the main pipeline has been run in this repository
if(nzchar(Sys.getenv("ASCENT_PIPELINE"))||all(file.exists("ascent_tables/ascent_daily.csv","ascent_tables/ascent_daily_first_humidity.csv"))) S<-c(S,"5_prepare_ascent.R","6_ascent_to_uk_and_attenuation.R") else cat("Steps 5 and 6 are left out: they need the ASCENT stages of the main pipeline, which use PurpleAir data that are not in the repository\n")
S<-c(S,"7_attenuation_and_water_uptake.R","8_humidity_quality.R","npl_figure17_check.R")
tryCatch(for(f in S) source(f),finally={sink(); close(con)})
