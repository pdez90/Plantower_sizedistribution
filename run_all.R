# run_all.R: the whole analysis, in order, each script in its own clean R session.
#   Rscript run_all.R                 everything
#   Rscript run_all.R jpl v3          only the named stages (setup must have been run once)
#   Rscript run_all.R from=v3         that stage and all later ones
#   Rscript run_all.R comp2 tables start=figure1_sites.R   those stages, beginning at that script of the first one (to resume after a stop)
# Stages: setup wu_boor jpl ascent comp1 original median v3 comp2 optics detection_humidity limit figure5 tm versions manchester london common_model small_particles optical_calibration figures_us_uk tables
# A script that fails is reported and the run stops, so that later results never rest on a missing step. Logs in logs/, times in logs/status_<stage>.csv
if(!file.exists("run_all.R")) stop("Run this from the main folder of the repository"); Sys.setenv(LC_ALL="C") # one text and sorting convention for every script, whatever the computer uses
UTF8 <- local({ old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE",old)); for(l in c("en_US.UTF-8","C.UTF-8")) if(nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE",l)))) return(paste0("LC_ALL=",l)); stop("This computer has neither en_US.UTF-8 nor C.UTF-8") }) # for scripts with symbols such as the micro sign
a <- commandArgs(TRUE); O <- "ascent_purpleair/mechanism"
source("config.R"); US <- file.exists("aim1_composition/output/connect_days.csv")||file.exists(RAW$purpleair) # US results at hand, or the data to make them
S <- list(); st <- function(stage,script,args="",env="",wd=".",log=NULL,also=NULL) S[[length(S)+1]] <<- list(stage=stage,script=script,args=args,env=env,wd=wd,log=log,also=also)
st("setup","00_setup.R")
## Published urban size distributions (Wu and Boor 2021)
for(f in c("wu_boor_parse.R","wu_boor_response.R","wu_boor_extrapolation.R")) st("wu_boor",f,wd="wu_boor")
## JPL
st("jpl","R/01_jpl_daily_files.R"); st("jpl","aim1_composition/make_jpl_oc.R")
for(f in c("jpl_bias_analysis","jpl_size_range_tests","jpl_main_response","jpl_two_level_test","jpl_filter_interval_check","jpl_diameter_scenarios","jpl_extrapolation_test","jpl_sems_grimm_comparison")) st("jpl",paste0("R_analysis/",f,".R"))
st("jpl","wu_boor_figure2.R",wd="wu_boor"); st("jpl","aim1_composition/jpl_size_by_filter.R",c("inputs/jpl_instruments","aim1_composition/output/jpl_prep"))
for(f in c("jpl_qc_table","jpl_composition_check")) st("jpl",paste0("R_analysis/",f,".R"))
## ASCENT: raw files to one hourly table. Downloads are not repeated (04_download.R and 04b_download_ascent_sequential.R are there if needed)
s <- "ascent_purpleair/scripts/"; st("ascent","R/02_ascent_instrument_settings.R"); st("ascent",paste0(s,"01_extract_parquet_5km.R")); st("ascent",paste0(s,"02_sensor_table.R")); for(k in c("indoor","outdoor")) st("ascent",paste0(s,"03_check_source_files.R"),k)
st("ascent",paste0(s,"05_site_coordinates.R")); for(k in c("88101","88502","TEMP","RH_DP")) st("ascent",paste0(s,"06_epa_extract.R"),k); for(k in c("SMPS","ACSM","Xact","AE33")) st("ascent",paste0(s,"07_ascent_parse.R"),k)
for(f in c("08_overlap","09_input_checks","build_merged_hourly","rh_sensor_fix","10_size_plausibility","bias_vs_size")) st("ascent",paste0(s,f,".R"))
## Composition work, first part (its results are inputs of the size work)
st("comp1","aim1_composition/composition_transfer.R",also="aim1_composition/run_log.txt"); st("comp1","aim1_composition/transfer_refitted_intervals.R"); st("comp1","aim1_composition/connect_size_composition.R",also="aim1_composition/connect_log_rerun.txt")
## Size and mechanism work. original = one designated monitor per station; median = median of monitors; v3 = median without Rubidoux 18-30 July 2024 (primary)
abc <- c("00_predicted_response_definition","04_versions","05_sign_reversal","09_averaging_contrast","07_nested","07b_nested_files","03c_fixed_shapes","06b_signal_vs_volume","06_direct_and_site","08_transfer","08b_shared_error","11_synthetic_noise","12 main","12 error","12 decor","12 coarse","12b_station_sensitivity","15_probability_check","16_noise_settings_table","03_recovery_simulation","03d_smooth_curve","17b_shared_response_ascent","18_diameter_scenarios","19_humidity_check","13_density_by_size","23_extrapolation_results","24_surplus_checks","25_surplus_causes","26_surplus_tests","27_surplus_robustness","28_surplus_volume_test","10_figures","14_synthetic_figure")
run3 <- function(stage,d,x) for(f in x) { p <- strsplit(f," ")[[1]]; st(stage,paste0(d,"/",if(p[1]=="12") "12_synthetic_experiment" else p[1],".R"),if(length(p)>1) p[2] else "") }
d <- paste0(O,"/scripts"); run3("original",d,c("01_prep","02_check_figure5","17_shared_response_check")); i <- match("23_extrapolation_results",abc); run3("original",d,abc[seq_len(i-1)]); st("original",paste0(d,"/20_extended_predictors.R")); run3("original",d,c("21_size_bins_missing","22_extrapolation_fits")); st("original",paste0(d,"/20_extended_predictors.R"),paste0(d,"/extend_sizes_wb.R")); run3("original",d,abc[i:length(abc)]); run3("original",d,"response_curves_check")
run3("original",d,c("29_monitor_choice","30_excluded_monitors","31_duplicate_rows","32_station_qc","33_rubidoux_channels","34_settings_and_curve","36_dead_kept_monitors","35_reasons_and_tables"))
P <- function(stage,k) { q <- paste0("MR_OUT=mechanism/",k,"/output/P_corrected_work"); d <- paste0(O,"/",k,"/scripts/"); st(stage,"R/03_helpers_between_stages.R",if(k=="primary_v3") "P_v3" else "P_median"); for(f in list(c("12_synthetic_experiment","main"),c("12b_station_sensitivity",""),c("15_probability_check",""))) st(stage,paste0(d,f[1],".R"),f[2],c(q,"SCAN_ZETA=1.136"),log=paste0("P_",f[1])) }
d <- paste0(O,"/median_rule/scripts"); st("median","R/03_helpers_between_stages.R","to_median"); run3("median",d,"01_prep"); st("median","R/03_helpers_between_stages.R","no_near_zero"); run3("median",d,c("bias_vs_size",abc)); run3("median",d,"41_checks"); st("median",paste0(d,"/50_scan_settings_and_fire.R"),"work/ascent_smps_settings.csv"); run3("median",d,"51_scan_correction"); P("median","median_rule"); run3("median",d,c("40_compare","52_corrected_predictors","42_old_vs_new","43_tables_and_index"))
d <- paste0(O,"/primary_v3/scripts"); run3("v3",d,"01_exclude_july"); st("v3","R/03_helpers_between_stages.R","to_v3"); run3("v3",d,c("bias_vs_size",abc[abc!="12c_wins_by_volume_range"])); st("v3",paste0(d,"/12c_wins_by_volume_range.R")); st("v3",paste0(d,"/12c_wins_by_volume_range.R"),env=c("MR_OUT=mechanism/median_rule/output","TAG=_with_july"),log="12c_with_july"); st("v3","R/04_move_july_file.R")
run3("v3",d,"41_checks"); st("v3",paste0(d,"/50_scan_settings_and_fire.R"),"work/ascent_smps_settings.csv"); run3("v3",d,"51_scan_correction"); P("v3","primary_v3"); run3("v3",d,c("40_compare","44_other_stations_check","52_corrected_predictors","42_old_vs_new","43_tables_and_index"))
## Composition work, second part
s <- "aim1_composition/"; for(f in c("followup_checks","size_response_versions","paper_followups","paper_followups_V1","nested_refitted_intervals","paper_figures","paper_sim_sensitivity","crustal_elements","crustal_followup","extrapolation_calibration","figure1_sites","monitor_rule_check")) st("comp2",paste0(s,f,".R"))
st("comp2",paste0(s,"smps_correction_daily.R"),paste0(O,"/primary_v3/output/P_corrected_predictors.csv")); st("comp2",paste0(s,"smps_correction_check.R"),"aim1_composition/output/smps_correction_daily.csv"); for(f in c("same_hours_check","jpl_organic_check","flexible_models_check","baseline_comparisons")) st("comp2",paste0(s,f,".R"))
st("comp2",paste0(s,"water_uptake_test.R"),c(".","aim1_composition/output")) # after baseline_comparisons.R: it checks that M1 and M3 are reproduced
st("comp2",paste0(s,"simple_linear.R"),c(".","aim1_composition/output","aim1_composition")) # also after baseline_comparisons.R
st("comp2","R_analysis/misclassification_test.R",c(".","inputs/jpl_instruments","R_analysis")) # needs the primary_v3 results
for(f in c("humidity_scenarios","humidity_factorial")) st("comp2",paste0("ascent_purpleair/scripts/",f,".R")) # effect of the humidity correction on local calibration
## Optical model with composition, water uptake and attenuation of small particles
for(f in c("01_prepare","02_step0","03_models","04_test1_attenuation","05_test2_models","06_added_checks","07_independent_check","08_figures","09_export_size_bins")) st("optics",paste0("scripts/",f,".R"),wd="ascent_optics_composition",log=paste0(f))
## Water uptake with the humidity where particles are detected (exploratory)
for(f in c("detection_humidity_ascent","dew_point_check","attenuation_by_water_ascent")) st("detection_humidity",paste0(f,".R"),args=c("..","."),wd="detection_humidity")
## Particle counts at JPL: test of the 0.30 um detection limit (Section S3.5)
for(f in c("01_test","02_mie","03_figure","04_ascent_inventory")) st("limit",paste0("scripts/",f,".R"),wd="detection_limit_check",log=f)
## Response function against the published curves of Ouimette et al. (2024). Needs the results of jpl, v3 and optics
st("figure5","1_trace_curves.R",wd="figure5_check"); st("figure5","2_compare.R",wd="figure5_check"); st("figure5","3_figure.R",env=UTF8,wd="figure5_check"); st("figure5","4_ambient_check.R","..",wd="figure5_check")
## Table Mountain, Colorado: calculated scattering and the sensor model. Needs only the Zenodo files
st("tm","table_mountain/table_mountain_analysis.R",c("inputs/table_mountain","table_mountain/output"),env=UTF8)
## PMS5003 versions of the monitors, inferred from particle counts (Section S2)
st("versions","sensor_versions/scripts/01_generation_tables.R")
## Manchester, from the hourly and daily tables: see manchester/README.md
st("manchester","run_all.R",env=UTF8,wd="manchester")
## London Honor Oak Park and Manchester: see london/README_london.md
st("london","run_all_london.R",env=UTF8,wd="london")
## The same physical model at every site, and its transfer. Needs the size bins of the v3 stage (PurpleAir data)
if(US) for(f in c("common_model","transfer_pairs")) st("common_model",paste0(f,".R"),args=c("..","../london","."),wd="common_model")
## Effective response of the sensor to small particles. Needs the ASCENT stages (PurpleAir data), Manchester, London and the Table Mountain files
if(US) st("small_particles","run_all.R",args=c("../london","../manchester","../ascent_purpleair/mechanism/primary_v3/output/hourly_bins.rds","../aim1_composition/output/connect_days.csv","../inputs/table_mountain","local_only","results"),env="OPENBLAS_NUM_THREADS=1",wd="small_particle_response")
## Does a better optical response give a better calibration? Needs the ASCENT stages (PurpleAir data) and London
if(US) st("optical_calibration","optical_response_to_calibration.R",args=c("../london","../ascent_optics_composition/local_only/ascent_size_bins_518_days.csv.gz","results"),env="OPENBLAS_NUM_THREADS=1",wd="optical_response_to_calibration")
## Figures 1 to 6 and S7. The tables of Figure 1 need the ASCENT stages (PurpleAir data); without them the released tables are used
if(US) st("figures_us_uk","figure_1_us_uk_data.R",args=c("..","../london","."),env=UTF8,wd="figures_us_uk")
for(f in c("refitted_intervals","figure_1_us_uk","figure_S7_uk_sites","figures_2_3_4","figures_5_6_cross_site")) st("figures_us_uk",paste0(f,".R"),env=UTF8,wd="figures_us_uk")
for(f in list.files("R","^[5-9][0-9]_.*R$")) st("tables",paste0("R/",f))

al <- unique(vapply(S,`[[`,"","stage")); fr <- sub("from=","",grep("^from=",a,value=TRUE)); sk <- sub("start=","",grep("^start=",a,value=TRUE)); a <- a[!grepl("^start=",a)]; w <- if(length(fr)) al[match(fr,al):length(al)] else if(length(a)) a else al; stopifnot(all(w%in%al)); dir.create("logs",FALSE)
bin <- file.path(R.home("bin"),"Rscript"); root <- getwd(); T0 <- Sys.time()
for(g in w) { X <- Filter(function(z) z$stage==g,S); out <- NULL
  if(length(sk)&&g==w[1]) X <- X[match(sk,basename(vapply(X,`[[`,"","script"))):length(X)]
  for(z in X) { setwd(root); lg <- file.path(root,"logs",sprintf("%s_%s%s.log",g,if(is.null(z$log)) tools::file_path_sans_ext(basename(z$script)) else z$log,if(nzchar(z$args[1])) paste0("_",gsub("[^A-Za-z0-9]","",basename(z$args[1]))) else "")); setwd(z$wd); t0 <- Sys.time()
    e <- z$env[nzchar(z$env)]; r <- system2(bin,c("--no-save","--no-restore","--no-init-file","--no-site-file",shQuote(z$script),shQuote(z$args[nzchar(z$args)])),stdout=lg,stderr=lg,env=e); setwd(root)
    if(!is.null(z$also)) file.copy(lg,z$also,overwrite=TRUE); m <- round(as.numeric(difftime(Sys.time(),t0,units="mins")),2); out <- rbind(out,data.frame(stage=g,script=z$script,args=paste(z$args,collapse=" "),minutes=m,exit=r)); write.csv(out,sprintf("logs/status_%s.csv",g),row.names=FALSE)
    cat(format(Sys.time(),"%H:%M:%S"),g,basename(z$script),z$args[1],m,"min",if(r) "FAILED" else "","\n"); if(r) { cat("Stopped. See",lg,"\n"); quit(status=1) } } }
cat("finished",paste(w,collapse=", "),"in",round(as.numeric(difftime(Sys.time(),T0,units="mins")),1),"min\n")
