# 09_export_size_bins.R: ASCENT size bins of the 518 station-days in one file, for the small-particle analysis. Needs steps 01 and 03.
# Run from ascent_optics_composition/. The file holds hourly PurpleAir values, so it stays in local_only/ and is not shared; the bin edges are in output/.
# reference_ug_m3 is the hourly reference PM2.5. It is empty in the few hours that the daily averages leave out, because PurpleAir, reference, humidity or temperature is missing.
# Hours without weather hold the mean of their day, as in the optical analysis. Humidity is after the correction of failed sensors.
suppressMessages(library(data.table)); X <- readRDS("local_only/hours.rds"); R <- readRDS("local_only/daily_R.rds")$R; S3 <- c("Rubidoux","LookRock","SouthDeKalb")
d <- merge(X$D[site%in%S3,.(site,day)],R[,.(site,day)],by=c("site","day")); stopifnot(nrow(d)==518); z <- X$z[d,on=.(site,day)]
o <- z[,.(site,hour_start_utc=format(hour,"%Y-%m-%dT%H:%M:%SZ"),day=as.Date(day,origin="1970-01-01"),pa_cf1_ug_m3=pa_h,reference_ug_m3=ref_h,housing_rh=100*rh_in,housing_temp_c=tc_in,outdoor_rh=100*rh_out,outdoor_temp_c=tc_out)]
N <- X$N[z$row,]; um <- X$um; n <- sprintf("dN_%.5f",um); colnames(N) <- n; o <- cbind(o,as.data.table(signif(N,6))); setorder(o,site,hour_start_utc); fwrite(o,"local_only/ascent_size_bins_518_days.csv.gz")
fwrite(data.table(column=n,midpoint_um=um,lower_um=um*10^(-1/256),upper_um=um*10^(1/256),unit="particles per cm3 in the bin, 1/128 decade wide"),"output/ascent_size_bin_edges.csv"); print(o[,.(hours=.N,days=uniqueN(day)),by=site])
