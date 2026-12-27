source(if(file.exists("sensor_key.R")) "sensor_key.R" else "../sensor_key.R") # sensor("M001") gives the sensor number of a code; the numbers are not published
# Metadata check: which Plantower version do the paper's PurpleAir monitors carry?  Descriptive only: no calibration or size model.
# Rule (written down in PurpleAir_EPA/pms_version/pull_pms_counts.py and rsig/rsig_classify.py): per channel, the median of hourly
# (count >= 0.5 um)/(count >= 0.3 um) over hours with 0.3 um count > 0; above 0.4 = "U" (PMS-U, newer), otherwise "O" (original).
suppressPackageStartupMessages({library(data.table);library(arrow)}); options(width=220)
P <- "."; PV <- "inputs/PurpleAir_EPA/pms_version"
OUT <- "sensor_versions/output"; LOC <- file.path(OUT,"local_only"); dir.create(LOC,FALSE,TRUE)
lab <- function(x) fifelse(is.na(x),"",fifelse(x>.4,"U","O")); med <- function(a,b){r<-(b/a)[is.finite(a)&is.finite(b)&a>0]; if(length(r)) median(r) else NA_real_}
A <- file.path(P,"ascent_purpleair")
## 1. monitors and days
k <- as.data.table(readRDS(file.path(A,"mechanism/primary_v3/output/kept_monitor_hours.rds")))
m <- as.data.table(read_parquet(file.path(A,"output/merged_hourly.parquet"),col_select=c("site","station","hour","local_std_day","pa_ascent_named","pa_dist_m","pa_n_readings","pa_cf1_a","pa_cf1_b","pa_ab_fail")))
size <- unique(as.data.table(readRDS(file.path(A,"mechanism/primary_v3/output/K3_main_days.rds")))[,tstrsplit(kid," ")]); setnames(size,c("site","day")); size[,day:=as.integer(day)]
cal <- fread(file.path(P,"aim1_composition/output/connect_days.csv"))[,.(site,day)]; tra <- fread(file.path(P,"aim1_composition/output/daily_input.csv"))[,.(site,day)]
DAYS <- rbind(size[,set:="size_only"],cal[,set:="calibration_533"],tra[,set:="transfer_5_stations"])
cat("Station-days\n"); print(dcast(DAYS,site~set,fun.aggregate=length,value.var="day"))
kd <- unique(k[,.(site,station,day)]); u <- merge(DAYS,kd,by=c("site","day"),allow.cartesian=TRUE)
cat("Station-days with no kept monitor:",nrow(fsetdiff(unique(DAYS[,.(site,day)]),unique(kd[,.(site,day)]))),"\n")
# composition_transfer.R applied its own copy of the health rule to every monitor in merged_hourly: does it give the same list?
mm <- m[pa_n_readings>=23&!is.na(pa_cf1_a+pa_cf1_b)]; h <- mm[,.(fail=mean(pa_ab_fail%in%TRUE)),.(site,station)]
a<-h[fail<=.10&site!="LaCasa",paste(site,station)]; b<-unique(k[site!="LaCasa",paste(site,station)]); cat("composition_transfer list = median-rule list:",setequal(a,b),"(",length(a),length(b),")\n")
per <- dcast(u,site+station~set,fun.aggregate=uniqueN,value.var="day"); per <- merge(unique(k[,.(site,station)]),per,by=c("site","station"),all.x=TRUE)
exc <- fsetdiff(unique(m[site%in%k$site&pa_dist_m<=350,.(site,station)]),unique(k[,.(site,station)])); per <- rbind(per[,status:="kept"],exc[,status:="left out (channels disagree)"],fill=TRUE)
per <- rbind(per,data.table(site="JPL",station=sensor("M149"),status="kept"),fill=TRUE)
per <- merge(per,m[,.(designated=any(pa_ascent_named%in%TRUE)),.(site,station)],by=c("site","station"),all.x=TRUE)
## 2. saved metadata
s <- fread(file.path(PV,"sensors.csv"),colClasses=c(sensor_index="character")); per <- merge(per,s[,.(station=sensor_index,first_archive=first_ts,last_archive=last_ts)],by="station",all.x=TRUE)
l <- fread("inputs/purpleair_sensorlist_2021-07-19.csv",colClasses="character",select=c("ID","Type")); per <- merge(per,l[!is.na(Type)&Type!="",.(station=ID,type_jul2021=Type)],by="station",all.x=TRUE)
w5 <- fread(file.path(A,"output/sensors_within_5km.csv"),colClasses=c(station="character")); per <- merge(per,w5[,.(station,n_positions)],by="station",all.x=TRUE)
hp <- as.data.table(read_parquet(file.path(A,"output/purpleair_outdoor_5km_hourly.parquet"),col_select=c("station","datetime_hr"))); hp[,station:=as.character(station)]
hp <- unique(hp[station%in%per$station]); setorder(hp,station,datetime_hr)
g <- hp[,.(first_hour=min(datetime_hr),last_hour=max(datetime_hr),longest_gap_days=round(max(c(0,diff(as.numeric(datetime_hr))/86400)),1),gaps_30d=sum(diff(as.numeric(datetime_hr))/86400>30)),station]; per <- merge(per,g,by="station",all.x=TRUE)
## 3. version: raw RSIG count snapshots, all paper monitors (also those outside the version work's own sensor list)
rd <- function(f){x<-fread(f,sep="\t",quote="",select=c(1,5,7),col.names=c("t","station","v"),colClasses=list(character=c(1,5)));x[station%in%per$station][,`:=`(v=suppressWarnings(as.numeric(v)),snapshot=substr(basename(f),1,10),cov=sub("^[^_]+_[^_]+_","",sub(".txt.gz","",basename(f))))]}
fs <- list.files(file.path(PV,"rsig/raw"),"_CONUS.*txt.gz$",full.names=TRUE); R <- unique(rbindlist(lapply(fs,rd)),by=c("snapshot","station","t","cov")); W <- dcast(R,snapshot+station+t~cov,value.var="v")
S <- W[,.(ratio_a=med(`0_3_um_count_a`,`0_5_um_count_a`),ratio_b=med(`0_3_um_count_b`,`0_5_um_count_b`),hours=.N,c03=median(c(`0_3_um_count_a`,`0_3_um_count_b`),na.rm=TRUE)),.(station,snapshot)][,code:=paste0(lab(ratio_a),lab(ratio_b))][code!=""]
v <- fread(file.path(PV,"rsig/rsig_versions_long.csv"),colClasses=c(sensor_index="character"))[,.(station=sensor_index,snapshot=as.character(snapshot),old=code)]
ck <- merge(S,v[station%in%per$station],by=c("station","snapshot"),all=TRUE); cat("Snapshots recomputed / in the earlier work / same label:",sum(!is.na(ck$code)),sum(!is.na(ck$old)),ck[,sum(code==old,na.rm=TRUE)],"\n")
S <- merge(S,per[,.(station,site,status)],by="station"); fwrite(S,file.path(LOC,"snapshots_DO_NOT_SHARE.csv"))
stu <- S[snapshot>="2022-12-01"&snapshot<="2024-12-31"]
q <- function(D,p) D[,setNames(list(.N,sum(grepl("U",code)),min(snapshot),max(snapshot),min(c(ratio_a,ratio_b),na.rm=TRUE),max(c(ratio_a,ratio_b),na.rm=TRUE)),paste0(p,c("n","n_U","first","last","min_ratio","max_ratio"))),station]
per <- merge(merge(per,q(S,"all_"),by="station",all.x=TRUE),q(stu,"study_"),by="station",all.x=TRUE)
## JPL: raw 10-min / 2-min counts in the JPL file, hourly means, then the same rule on first and last 7 days (as pull_pms_counts.py) and by month
j <- fread(file.path(P,"inputs/jpl_instruments/PurpleAir PA-II_2-min.csv")); setnames(j,1,"t"); j[,t:=as.POSIXct(t,format="%m/%d/%Y %I:%M:%S %p",tz="Etc/GMT+8")]; j <- unique(j[!is.na(t)],by="t")
cat("JPL sensor numbers in file:",uniqueN(j$sensor_index),"\n"); J <- j[,lapply(.SD,mean,na.rm=TRUE),.(hr=as.POSIXct(trunc(t,"hours"))),.SDcols=patterns("0\\.[35]_um_count")]; setnames(J,c("hr","a3","b3","a5","b5"))
jr <- function(D) D[,.(hours=.N,ratio_a=med(a3,a5),ratio_b=med(b3,b5))]
J7 <- rbind(first7=jr(J[hr<min(hr)+7*86400]),last7=jr(J[hr>max(hr)-7*86400]),all=jr(J),idcol="window"); print(J7); JM <- J[,.(hours=.N,ratio_a=med(a3,a5),ratio_b=med(b3,b5)),.(month=format(hr,"%Y-%m"))]; print(JM); cat("Longest JPL gap, days:",round(max(diff(as.numeric(sort(J$hr))))/86400,1),"\n")
fwrite(J7,file.path(OUT,"jpl_ratio_windows.csv")); fwrite(JM,file.path(OUT,"jpl_ratio_by_month.csv"))
jd <- fread(file.path(P,"aim1_composition/jpl_purpleair_filter_composition_days.csv")); cat("JPL filter days in file:",nrow(jd)," days with PurpleAir data:",uniqueN(as.Date(J$hr,tz="Etc/GMT+8")),"\n")
per[site=="JPL",`:=`(first_hour=min(J$hr),last_hour=max(J$hr),longest_gap_days=round(max(diff(as.numeric(sort(J$hr))))/86400,1))]
per[,label:=fifelse(is.na(all_n),"unknown",fifelse(all_n_U>0,"PMS-U in at least one snapshot","original in every snapshot"))]
per[,label_study:=fifelse(is.na(study_n),"no snapshot in study period",fifelse(study_n_U>0,"PMS-U","original"))]
setorder(per,status,site,station); fwrite(per,file.path(LOC,"per_monitor_DO_NOT_SHARE.csv")); print(per[,.(site,status,designated,size_only,calibration_533,transfer_5_stations,first_archive=substr(first_archive,1,10),type=!is.na(type_jul2021),n_positions,longest_gap_days,all_n,all_n_U,study_n,study_n_U,all_min_ratio=round(all_min_ratio,2),all_max_ratio=round(all_max_ratio,2))])
ST <- per[,.(monitors=.N,recorded_model=0L,recorded_hardware=0L,recorded_firmware=0L,recorded_creation_date=0L,type_PMS5003_listed_Jul2021=sum(!is.na(type_jul2021)),first_archive_min=min(substr(first_archive,1,10),na.rm=TRUE),first_archive_max=max(substr(first_archive,1,10),na.rm=TRUE),no_archive_date=sum(is.na(first_archive)),original=sum(label=="original in every snapshot"),PMS_U=sum(label%like%"PMS-U"),unknown_version=sum(label=="unknown"),labelled_in_study_period=sum(!is.na(study_n)),max_ratio=round(max(all_max_ratio,na.rm=TRUE),3)),.(status,site)]
ST <- merge(ST,dcast(DAYS,site~set,fun.aggregate=length,value.var="day"),by="site",all.x=TRUE)[order(status,site)]; print(ST); fwrite(ST,file.path(OUT,"station_table.csv"))
## days whose station value came only from monitors labelled original, or included an unlabelled one
u <- merge(u,per[,.(site,station,label)],by=c("site","station")); D <- u[,.(monitors=.N,unknown=sum(label=="unknown"),U=sum(label%like%"PMS-U")),.(set,site,day)]
DD <- D[,.(days=.N,only_original=sum(unknown==0&U==0),some_unknown=sum(unknown>0&unknown<monitors),only_unknown=sum(unknown==monitors),any_U=sum(U>0)),.(set,site)]; print(DD); fwrite(DD,file.path(OUT,"days_by_label.csv"))
## the same day table with labels from study-period snapshots only (Dec 2022 - Dec 2024)
u <- merge(u[,-"label"],per[,.(site,station,label_study)],by=c("site","station")); D <- u[,.(monitors=.N,no=sum(label_study=="no snapshot in study period"),U=sum(label_study=="PMS-U")),.(set,site,day)]
DS <- D[,.(days=.N,only_original=sum(no==0&U==0),some_without_study_snapshot=sum(no>0&no<monitors),only_without_study_snapshot=sum(no==monitors),any_U=sum(U>0)),.(set,site)][order(set,site)]; cat("\nStudy-period labels\n"); print(DS); fwrite(DS,file.path(OUT,"days_by_label_study_period.csv")); print(DS[,lapply(.SD,sum),set,.SDcols=days:any_U])
