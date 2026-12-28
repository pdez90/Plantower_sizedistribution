# rh_sensor_fix.R: leaves out failed humidity sensors and replaces the humidity at Look Rock. Rule: ascent_purpleair/rh_sensor_plan.md
# Runs after build_merged_hourly.R and changes pa_rh in merged_hourly.parquet; reported values stay in pa_rh_reported. The same table is then written as merged_hourly.csv.gz. Safe to run twice.
suppressPackageStartupMessages(library(data.table)); options(width=200,datatable.print.nrows=300)
F <- "./ascent_purpleair/output/merged_hourly.parquet"; m <- as.data.table(arrow::read_parquet(F)); if(!"pa_rh_reported"%in%names(m)) m[,pa_rh_reported:=pa_rh]; m[,pa_rh:=pa_rh_reported]
es <- function(t) 6.1094*exp(17.625*t/(t+243.04)); m[,ex:=pmin(100,epa_rh*es(epa_temp_c)/es(pa_temp_c))]; m[,ym:=format(hour,"%Y-%m",tz="UTC")]
C <- m[!is.na(pa_rh)&!is.na(ex),.(hours=.N,false_saturation=mean(pa_rh[ex<90]>=99),r=cor(pa_rh,ex),median_difference=median(pa_rh-ex)),by=.(site,station,ym)][hours>=100]
C[,failed:=false_saturation>=.05|r<.8|abs(median_difference)>15]; X <- C[failed==TRUE,.(first=min(ym),failing_months=.N),by=.(site,station)]; X <- merge(X,C[,.(months=.N),by=station],by="station"); print(X)
fwrite(C[order(site,station,ym)],"./ascent_purpleair/output/rh_sensor_check.csv"); fwrite(X[order(site,station)],"./ascent_purpleair/output/rh_sensors_left_out.csv")
m[X,cut:=i.first,on="station"]; had <- !is.na(m$pa_rh); m[!is.na(cut)&ym>=cut,pa_rh:=NA_real_]
# hours of a station that no longer have any humidity
h <- m[,.(before=any(!is.na(pa_rh_reported)),after=any(!is.na(pa_rh))),by=.(site,hour)][,.(hours=sum(before),lost=sum(before&!after)),by=site]; print(h); rec <- h[lost/hours>.05,site]; cat("humidity from the outdoor dew point at:",rec,"\n"); stopifnot(identical(rec,"LookRock"))
# hours without outdoor humidity or temperature: dew point interpolated in time between the nearest hours, for gaps of up to 30 hours
td <- function(e) { x <- log(e/6.1094); 243.04*x/(17.625-x) }
stopifnot(length(rec)==1); ep <- function(f,p) { x <- as.data.table(arrow::read_parquet(file.path("./ascent_purpleair/output",f)))[site==rec&param==p&aqs=="47-009-0101"&!is.na(value)][order(poc)]; if(p==62101) x[grepl("Fahren",units),value:=(value-32)*5/9]; x[,.(v=value[1]),by=hour] }
o <- merge(ep("epa_RH_DP_near.parquet",62201),ep("epa_TEMP_near.parquet",62101),by="hour",all=TRUE,suffixes=c("_rh","_t"))[,.(site=rec,hour,dew=td(v_rh/100*es(v_t)))]
o <- merge(o,unique(m[site==rec,.(site,hour)]),by=c("site","hour"),all=TRUE)[order(hour)]
g <- o[!is.na(dew)]; f <- approx(as.numeric(g$hour),g$dew,as.numeric(o$hour))$y; k <- findInterval(as.numeric(o$hour),as.numeric(g$hour)); wide <- as.numeric(g$hour)[pmin(k+1,nrow(g))]-as.numeric(g$hour)[pmax(k,1)]>31*3600
o[,was:=!is.na(dew)][was==FALSE,dew:=fifelse(wide[!o$was],NA_real_,f[!o$was])]; cat("hours with interpolated dew point:",o[was==FALSE&!is.na(dew),.N],"; still missing:",o[is.na(dew),.N],"\n")
m[o,dew:=i.dew,on=.(site,hour)]; m[site%in%rec,ex:=pmin(100,100*es(dew)/es(pa_temp_c))]
m[site%in%rec,pa_rh:=fifelse(is.na(pa_rh_reported),NA_real_,ex)]; m[,c("ex","ym","cut","dew"):=NULL]
print(m[,.(reported=mean(pa_rh_reported,na.rm=TRUE),used=mean(pa_rh,na.rm=TRUE),hours_reported=sum(!is.na(pa_rh_reported)),hours_used=sum(!is.na(pa_rh))),by=site]); arrow::write_parquet(m,F); fwrite(m,"./ascent_purpleair/output/merged_hourly.csv.gz")
D <- "./ascent_purpleair/output/merged_hourly_dictionary.csv"; dd <- fread(D)[column!="pa_rh_reported"]; r <- dd[column=="pa_rh"]; r[,`:=`(column="pa_rh_reported",source=paste0(source,", as reported"))]; dd[column=="pa_rh",source:="PurpleAir; failed sensors left out, and at Look Rock calculated from the outdoor dew point (rh_sensor_fix.R)"]; fwrite(rbind(dd,r),D)
# Look Rock days on which a sensor read 99% or more in at least 6 hours while less than 90% was expected (used in a sensitivity check)
w <- m[site=="LookRock"&!is.na(pa_rh_reported)&!is.na(pa_rh)&pa_rh_reported>=99&pa_rh<90,.(hours=uniqueN(hour)),by=.(day=as.integer(local_std_day))][hours>=6][order(day)]; cat("Look Rock days with false saturation:",nrow(w),"\n"); fwrite(w,"./ascent_purpleair/output/look_rock_false_saturation_days.csv")
