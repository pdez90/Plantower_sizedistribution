# build_merged_hourly.R
# One row per station x PurpleAir sensor x UTC hour (hour START), Dec 2022 - Dec 2024, for five ASCENT stations.
# Nothing is dropped for failing quality control: every source keeps its qc/flag columns.
# Run: Rscript build_merged_hourly.R      Reads only files already in ascent_purpleair/output.
suppressPackageStartupMessages(library(data.table))
source("./ascent_purpleair/scripts/stations.R"); source(file.path(OUT,"scripts/size_helpers.R")); source(file.path(OUT,"scripts/read_helpers.R"))
SITES <- c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville")
AQS   <- c(Rubidoux="06-065-8001",LookRock="47-009-0101",SouthDeKalb="13-089-0002",QueensCollege="36-081-0124",Lawrenceville="42-003-0008")
UTC_OFFSET <- c(Rubidoux=-8,LookRock=-5,SouthDeKalb=-5,QueensCollege=-5,Lawrenceville=-5)   # local STANDARD time
T0 <- as.POSIXct("2022-12-01",tz="UTC"); T1 <- as.POSIXct("2025-01-01",tz="UTC"); MAX_DIST <- 350   # m; ASCENT-named sensors are all inside this
rd <- function(f,...) as.data.table(arrow::read_parquet(file.path(OUT,"output",f),...))
one <- function(d,by) { stopifnot(!anyDuplicated(d,by=by)); invisible(d) }

## 1 PurpleAir
p <- rd("purpleair_outdoor_5km_hourly.parquet")[site%in%SITES & dist_m<=MAX_DIST & datetime_hr>=T0 & datetime_hr<T1]
p <- unique(p[order(station,datetime_hr,is.na(cf1_a)|is.na(cf1_b))],by=c("station","datetime_hr"))
sn <- fread(file.path(OUT,"output/sensors_within_5km.csv"),colClasses=c(station="character"))
p <- merge(p[,.(site,station,hour=datetime_hr,pa_dist_m=round(dist_m),pa_n_readings=n_obs,pa_cf1_a=cf1_a,pa_cf1_b=cf1_b,pa_atm_a=atm_a,pa_atm_b=atm_b,pa_rh=rh,pa_temp_c=temp_c,pa_pressure_hpa=pres_hpa)],
           sn[,.(station,pa_name=note,pa_pms_first=first_code,pa_pms_last=last_code)],by="station",all.x=TRUE)
p[,pa_ascent_named:=grepl("ascent",pa_name,ignore.case=TRUE)]
p[,pa_ab_diff:=abs(pa_cf1_a-pa_cf1_b)][,pa_ab_fail:=pa_ab_diff>5 & pa_ab_diff/((pa_cf1_a+pa_cf1_b)/2)>0.61]   # JPL rule

## 2 ASCENT SMPS: reported totals plus size measures. Common top bin 798.63 nm at every site/hour (upper edge ~806 nm)
s <- rd("ascent_SMPS_L2.parquet")[site%in%SITES]
D_LO_MID <- 12; D_HI_MID <- 798.7
kv <- strsplit(gsub('[{}" ]','',fifelse(is.na(s$concentration_json),"",s$concentration_json)),",")
lens <- lengths(kv); L <- data.table(i=rep(seq_along(kv),lens),x=unlist(kv)); L <- L[grepl(":",x,fixed=TRUE)]
L[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d),v=suppressWarnings(as.numeric(v)))][,x:=NULL]
L <- complete_scans(L)[d<=D_HI_MID]; ds <- sort(unique(L$d)); W <- matrix(0,nrow(s),length(ds)); W[cbind(L$i,match(L$d,ds))] <- L$v   # 0 = a measured zero, or below the first bin of that hour (20 nm or less)
has <- seq_len(nrow(s))%in%L$i; dl <- 1/128; N <- W*dl; um <- ds/1000                 # dN per bin, cm-3
wV <- pi/6*um^3; wP <- vapply(um,function(d) scatter(d)*sizing_eff(d),0); wPd <- wP*detect_eff(um)
V <- as.vector(N%*%wV); k1 <- um>=0.1; k2 <- um>=0.25
mmd <- { cv <- t(apply(sweep(N,2,wV,`*`),1,cumsum)); tot <- cv[,ncol(cv)]; cv <- cv/tot; vapply(seq_len(nrow(cv)),function(r) if(is.finite(tot[r])&&tot[r]>0){j<-which(cv[r,]>=.5)[1]; b<-if(j>1)cv[r,j-1]else 0; 1000*um[j]*10^(dl*((.5-b)/(cv[r,j]-b)-.5))}else NA_real_,0) }
sz <- data.table(site=s$site,hour=s$hour,smps_qc=s$qc_outcome,smps_flag=s$flag,smps_scans=s$sample_count,smps_stp_factor=s$stp_factor,
  smps_number_cm3=s$number_concentration_1_cm3,smps_volume_um3_cm3=s$volume_concentration_um3_cm3,smps_median_nm=s$median_nm,smps_geo_mean_nm=s$geo_mean_nm,smps_mode_nm=s$mode_nm,smps_geo_sd=s$geo_std_dev,
  size_vol_lt081=V,size_smd_010_081=1000*sauter(N[,k1],um[k1]),size_smd_025_081=1000*sauter(N[,k2],um[k2]),size_mmd_lt081=mmd,
  size_pred_abs=as.vector(N%*%wP),size_pred_abs_limit=as.vector(N%*%wPd))
sz[,`:=`(size_pred=size_pred_abs/size_vol_lt081,size_pred_limit=size_pred_abs_limit/size_vol_lt081)]
sc <- grep("^size_",names(sz),value=TRUE); sz[!has,(sc):=NA_real_]; one(sz,c("site","hour"))

## 3 ASCENT composition
a <- rd("ascent_ACSM_L2.parquet")[site%in%SITES]; drop <- c("site_number","site_code","sample_datetime_UTC","file","comment")
a[,(intersect(drop,names(a))):=NULL]; setnames(a,setdiff(names(a),c("site","hour")),paste0("acsm_",sub("qc_outcome","qc",setdiff(names(a),c("site","hour")))))
b <- rd("ascent_AE33_L2.parquet",col_select=c("site","hour","qc_outcome","flag","sample_count",paste0("bc_",1:7,"_STP_ng_m3")))[site%in%SITES]
b <- unique(b[order(site,hour,qc_outcome,-sample_count)],by=c("site","hour")); setnames(b,c("qc_outcome","flag","sample_count",paste0("bc_",1:7,"_STP_ng_m3")),c("bc_qc","bc_flag","bc_minutes",paste0("bc",1:7,"_STP_ng_m3")))   # month-edge hours appear in two files: keep best qc, most minutes
x <- rd("ascent_Xact_L2.parquet",col_select=c("site","hour","sample_type","element","concentration_stp_ng_m3","uncertainty_stp_ng_m3","qc_outcome","flag","sample_time_min"))[site%in%SITES&sample_type=="sample"]
x <- expand_samples(x)   # 4 h samples (Look Rock) repeated over the hours they cover
x <- unique(x[order(site,hour,element,qc_outcome,sample_time_min)],by=c("site","hour","element"))   # one record per hour: best qc, then the shortest sample, then the first in the files
xw <- dcast(x,site+hour~element,value.var=c("concentration_stp_ng_m3","uncertainty_stp_ng_m3","qc_outcome","flag"))
setnames(xw,sub("^concentration_stp_ng_m3_(.*)","xact_\\1_STP_ng_m3",names(xw))); setnames(xw,sub("^uncertainty_stp_ng_m3_(.*)","xact_\\1_unc_STP_ng_m3",names(xw))); setnames(xw,sub("^qc_outcome_(.*)","xact_\\1_qc",names(xw))); setnames(xw,sub("^flag_(.*)","xact_\\1_flag",names(xw)))
xw <- merge(xw,x[,.(xact_sample_min=min(sample_time_min)),by=.(site,hour)],by=c("site","hour"))

## 4 EPA AQS. T640/T640X changed in mid-2023 to "Network Data Alignment"; earlier hours have an EPA-corrected copy (method 7xx), used so the series is consistent
e <- rbind(rd("epa_88101_near.parquet"),rd("epa_88502_near.parquet"))[site%in%SITES & aqs==AQS[site] & !is.na(value) & hour>=T0-86400 & hour<T1]
e[,pr:=fcase(mcode%in%c(736,738),1L,default=2L)]; r <- e[order(site,hour,pr,param)][,.(ref_pm25=value[1],ref_param=param[1],ref_method_code=mcode[1],ref_method=method[1],ref_qualifier=qual[1],ref_pm25_uncorrected=if(any(mcode%in%c(236,238)))value[mcode%in%c(236,238)][1] else NA_real_),by=.(site,hour)]
mt <- function(f,par,nm) { m <- rd(f)[site%in%SITES&param==par&!is.na(value)&hour>=T0-86400&hour<T1]; bst <- m[,.(n=uniqueN(hour),d=dist_m[1]),by=.(site,aqs)][n>5000][order(site,d)][,.SD[1],by=site]
  m <- merge(m,bst[,.(site,aqs)],by=c("site","aqs"))[order(poc)][,.(v=value[1],u=units[1],dd=round(dist_m[1])),by=.(site,hour)]; if(par==62101) m[grepl("Fahren",u),v:=(v-32)*5/9]; cat(nm,"units:",unique(m$u),"\n"); setnames(m[,.(site,hour,v,dd)],c("v","dd"),c(nm,paste0(nm,"_dist_m"))) }
Tm <- mt("epa_TEMP_near.parquet",62101,"epa_temp_c"); Rh <- mt("epa_RH_DP_near.parquet",62201,"epa_rh")

## 5 merge (PurpleAir sensor-hours are the frame) and write
m <- p; for(d in list(sz,r,Tm,Rh,a,b,xw)) { n<-nrow(m); m <- merge(m,d,by=c("site","hour"),all.x=TRUE); stopifnot(nrow(m)==n) }
m[,`:=`(utc_offset_std=UTC_OFFSET[site])]; m[,local_std_day:=as.Date(hour+3600*utc_offset_std,tz="UTC")]
# Month-level plausibility of the size data (a flag only, nothing removed): median 1.5 g/cm3 x volume / reference between 0.4 and 2,
# and rank correlation of volume with the reference >= 0.3, over hours with smps_qc 1 and reference >= 1 ug/m3. NA if no such hours.
pl <- unique(m[smps_qc==1&ref_pm25>=1&is.finite(size_vol_lt081)],by=c("site","hour"))[,.(q=median(1.5*size_vol_lt081/ref_pm25),r=cor(size_vol_lt081,ref_pm25,method="spearman")),by=.(site,ym=format(hour,"%Y-%m",tz="UTC"))]
pl[,smps_month_plausible:=q>=0.4&q<=2&r>=0.3]; print(pl[smps_month_plausible==FALSE|is.na(smps_month_plausible)]); m[,ym:=format(hour,"%Y-%m",tz="UTC")]; m[pl,smps_month_plausible:=i.smps_month_plausible,on=.(site,ym)]; m[,ym:=NULL]
setcolorder(m,c("site","station","hour","utc_offset_std","local_std_day","pa_name","pa_ascent_named")); setorder(m,site,station,hour); one(m,c("station","hour"))
arrow::write_parquet(m,file.path(OUT,"output/merged_hourly.parquet")); unlink(file.path(OUT,"output/merged_hourly.csv.gz"))   # rh_sensor_fix.R, the next step, corrects the humidity and writes the final table as Parquet and CSV
dd <- data.table(column=names(m)); src<-function(n) fcase(grepl("^pa_",n)|n=="station","PurpleAir (outdoor_with_gee_hourly_UTC.parquet)",grepl("^smps_",n),"ASCENT SMPS Level 2",grepl("^size_",n),"Calculated here from ASCENT SMPS size bins 13-806 nm (mobility diameter)",grepl("^ref_",n),"EPA AQS hourly PM2.5, monitor at the station",grepl("^epa_",n),"EPA AQS hourly RH/temperature, nearest monitor (distance in _dist_m)",grepl("^acsm_",n),"ASCENT ACSM Level 2",grepl("^bc",n),"ASCENT AE33 Level 2",grepl("^xact_",n),"ASCENT Xact Level 2",default="Key/derived")
un<-function(n) fcase(grepl("_flag$",n),"EBAS flag code(s)",grepl("_qc$",n),"1 good, 2 not evaluated, 3 questionable, 4 bad, 9 missing",grepl("STP_ng_m3",n),"ng/m3 at 0 C, 101325 Pa",grepl("STP_ug_m3",n),"ug/m3 at 0 C, 101325 Pa",grepl("^pa_(cf1|atm|ab_diff)",n)|n%in%c("ref_pm25","ref_pm25_uncorrected"),"ug/m3",grepl("_rh$",n),"%",grepl("temp_c$",n),"deg C",n=="pa_pressure_hpa","hPa",grepl("_nm$|smd|mmd",n),"nm",grepl("dist_m$",n),"m",n=="smps_number_cm3","1/cm3, sample conditions",grepl("volume|_vol_",n),"um3/cm3, sample conditions",grepl("pred_abs",n),"relative scattering signal per cm3 (model, arbitrary units)",grepl("size_pred",n),"relative scattering signal per unit volume (model)",grepl("sample_min|minutes",n),"minutes",n%in%c("pa_n_readings"),"count of 2-min readings",n%in%c("smps_scans","acsm_sample_count"),"count",n=="utc_offset_std","hours",default="-")
dd[,`:=`(unit=un(column),source=src(column),time_convention=fcase(column%in%c("site","station","utc_offset_std","pa_name","pa_ascent_named","pa_dist_m","pa_pms_first","pa_pms_last","epa_temp_c_dist_m","epa_rh_dist_m"),"not time-varying or a label",column=="hour","UTC, START of hour",column=="local_std_day","local standard time day, no daylight saving",grepl("^xact_",column),"hour(s) covered by the sample; 4 h samples (Look Rock) are repeated over 4 rows",default="average over the UTC hour in the hour column"))]
dd[column=="smps_month_plausible",`:=`(unit="TRUE/FALSE",source="Derived here: monthly median of 1.5 g/cm3 x SMPS volume / reference is 0.4-2 and rank correlation >= 0.3",time_convention="one value per calendar month (UTC)")]
fwrite(dd,file.path(OUT,"output/merged_hourly_dictionary.csv"))
cat("rows",nrow(m),"columns",ncol(m),"\n"); print(m[,.(rows=.N,sensors=uniqueN(station),hours=uniqueN(hour),named=sum(pa_ascent_named),size_ok=sum(smps_qc==1,na.rm=T),ref=sum(!is.na(ref_pm25)),acsm_ok=sum(acsm_qc==1,na.rm=T)),by=site])
print(m[pa_ascent_named==TRUE,.(rows=.N,AB_ok=sum(!pa_ab_fail,na.rm=T),plus_size=sum(!pa_ab_fail&smps_qc==1,na.rm=T),plus_ref=sum(!pa_ab_fail&smps_qc==1&!is.na(ref_pm25),na.rm=T),plus_acsm=sum(!pa_ab_fail&smps_qc==1&!is.na(ref_pm25)&acsm_qc==1,na.rm=T),first=min(hour),last=max(hour)),by=.(site,station)])
q<-m[smps_qc==1]; print(q[,.(vol_check=median(size_vol_lt081/smps_volume_um3_cm3),smd01=median(size_smd_010_081),smd025=median(size_smd_025_081),mmd=median(size_mmd_lt081)),by=site]); print(m[,.N,by=.(site,ref_method_code,epa_rh_dist_m)])
