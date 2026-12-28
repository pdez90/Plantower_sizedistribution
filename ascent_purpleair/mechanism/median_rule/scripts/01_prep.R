# 01_prep.R (median rule): hourly PurpleAir = median of the kept monitors within 350 m, as in aim1_composition/composition_transfer.R. Otherwise the same steps as mechanism/scripts/01_prep.R
# Writes merged_median.parquet (one row per station and hour, six stations), hourly_bins.rds (four stations, native size bins) and A_filter_table.csv
suppressPackageStartupMessages(library(data.table)); options(width=200)
OUT <- "./ascent_purpleair"; source(file.path(OUT,"scripts/size_helpers.R")); M <- file.path(OUT,"mechanism/median_rule/output")
rd <- function(f,...) as.data.table(arrow::read_parquet(file.path(OUT,"output",f),...)); T0 <- as.POSIXct("2022-12-01",tz="UTC"); T1 <- as.POSIXct("2025-01-01",tz="UTC")
S4 <- c("Rubidoux","LookRock","SouthDeKalb","LaCasa"); OFF <- c(Rubidoux=-8,LookRock=-5,SouthDeKalb=-5,LaCasa=-7,QueensCollege=-5,Lawrenceville=-5)
DROP <- strsplit(Sys.getenv("DROP_MONITORS",""),",")[[1]]; SFX <- Sys.getenv("SUFFIX","")      # used only for the check without the two near-zero monitors
v <- c("site","station","hour","local_std_day","pa_dist_m","pa_n_readings","pa_cf1_a","pa_cf1_b","pa_ab_fail","pa_rh","pa_temp_c","smps_qc","smps_month_plausible","ref_pm25","epa_rh","epa_temp_c","acsm_qc","acsm_organics_STP_ug_m3","acsm_sulfate_STP_ug_m3","acsm_nitrate_STP_ug_m3","acsm_ammonium_STP_ug_m3","bc_qc","bc_flag","bc6_STP_ng_m3","size_vol_lt081","size_smd_010_081","size_smd_025_081","size_mmd_lt081","size_pred","size_pred_limit","size_pred_abs","size_pred_abs_limit")
m <- rd("merged_hourly.parquet",col_select=all_of(v)); stopifnot(max(m$pa_dist_m)<=350)
# La Casa: every monitor within 350 m, station data as in mechanism/scripts/01_prep.R
p <- rd("purpleair_outdoor_5km_hourly.parquet")[site=="LaCasa"&dist_m<=350&datetime_hr>=T0&datetime_hr<T1]; p <- unique(p[order(station,datetime_hr,is.na(cf1_a)|is.na(cf1_b))],by=c("station","datetime_hr"))
l <- p[,.(site="LaCasa",station,pa_dist_m=dist_m,hour=datetime_hr,local_std_day=as.Date(datetime_hr-7*3600,tz="UTC"),pa_n_readings=n_obs,pa_cf1_a=cf1_a,pa_cf1_b=cf1_b,pa_rh=rh,pa_temp_c=temp_c)]
l[,pa_ab_fail:=abs(pa_cf1_a-pa_cf1_b)>5&abs(pa_cf1_a-pa_cf1_b)/((pa_cf1_a+pa_cf1_b)/2)>.61]
s <- rd("ascent_SMPS_L2.parquet",col_select=c("site","hour","qc_outcome","volume_concentration_um3_cm3","concentration_json"))[site%in%S4]
kv <- strsplit(gsub('[{}" ]','',fifelse(is.na(s$concentration_json),"",s$concentration_json)),","); L <- data.table(i=rep(seq_along(kv),lengths(kv)),x=unlist(kv))[grepl(":",x,fixed=TRUE)]
L[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d),v=suppressWarnings(as.numeric(v)))]; source(file.path(OUT,"scripts/read_helpers.R")); L <- complete_scans(L)[d<=798.7]; ds <- sort(unique(L$d))
W <- matrix(0,nrow(s),length(ds)); W[cbind(L$i,match(L$d,ds))] <- L$v; N <- W/128; um <- ds/1000; has <- seq_len(nrow(s))%in%L$i; s[,`:=`(ix=.I,concentration_json=NULL,V=as.vector(N%*%(pi/6*um^3)))]
q <- s[site=="LaCasa"]; l <- merge(l,q[,.(hour,smps_qc=qc_outcome)],by="hour",all.x=TRUE)
e <- rbind(rd("epa_88101_near.parquet"),rd("epa_88502_near.parquet"))[site=="LaCasa"&aqs=="08-031-0026"&!is.na(value)]; e[,pr:=fcase(mcode%in%c(736,738),1L,default=2L)]; l <- merge(l,e[order(hour,pr,param)][,.(ref_pm25=value[1]),by=hour],by="hour",all.x=TRUE)
h <- rd("epa_RH_DP_near.parquet")[site=="LaCasa"&aqs=="08-031-0026"&param==62201&!is.na(value)]; l <- merge(l,h[order(poc)][,.(epa_rh=value[1]),by=hour],by="hour",all.x=TRUE)
h <- rd("epa_TEMP_near.parquet")[site=="LaCasa"&aqs=="08-031-0026"&param==62101&!is.na(value)]; h[grepl("Fahren",units),value:=(value-32)*5/9]; l <- merge(l,h[order(poc)][,.(epa_temp_c=value[1]),by=hour],by="hour",all.x=TRUE)
a <- rd("ascent_ACSM_L2.parquet")[site=="LaCasa"]; sp <- c("organics","sulfate","nitrate","ammonium"); a <- a[,c(list(hour=hour,acsm_qc=qc_outcome),setNames(.SD,paste0("acsm_",sp,"_STP_ug_m3"))),.SDcols=paste0(sp,"_STP_ug_m3")]; l <- merge(l,unique(a,by="hour"),by="hour",all.x=TRUE)
b <- rd("ascent_AE33_L2.parquet",col_select=c("site","hour","qc_outcome","flag","sample_count","bc_6_STP_ng_m3"))[site=="LaCasa"]; b <- unique(b[order(hour,qc_outcome,-sample_count)],by="hour")[,.(hour,bc_qc=qc_outcome,bc_flag=flag,bc6_STP_ng_m3=bc_6_STP_ng_m3)]; l <- merge(l,b,by="hour",all.x=TRUE)
# size months at La Casa: the flags already in use (hours of the designated monitor), so that this setting does not move with the monitor rule
sth <- as.data.table(readRDS(file.path(OUT,"mechanism/output/M_station_hours.rds")))[site=="LaCasa",.(hour,smps_month_plausible=plaus%in%TRUE)]; l <- merge(l,sth,by="hour",all.x=TRUE)
m <- rbind(m,l,fill=TRUE); m[,pa:=(pa_cf1_a+pa_cf1_b)/2]
g <- m[pa_n_readings>=23&!is.na(pa)]; HL <- g[,.(hours=.N,fail=mean(pa_ab_fail%in%TRUE),dist_m=pa_dist_m[1]),by=.(site,station)][,kept:=fail<=.10&!station%in%DROP]; k <- g[!(pa_ab_fail%in%TRUE)][HL[kept==TRUE,.(site,station)],on=.(site,station),nomatch=0]
if(SFX=="") saveRDS(k[,.(site,station,hour,day=as.integer(local_std_day),pa)],file.path(M,"kept_monitor_hours.rds"))
st <- setdiff(names(m),c("station","pa_dist_m","pa_n_readings","pa_cf1_a","pa_cf1_b","pa_ab_fail","pa_rh","pa_temp_c","pa","site","hour"))
bad <- k[,lapply(.SD,uniqueN),by=.(site,hour),.SDcols=st][,lapply(.SD,max),.SDcols=st]; stopifnot(max(unlist(bad))==1)      # station data are the same on every monitor's row
x <- k[,.(pa=median(pa),monitors=.N,pa_cf1_a=median(pa_cf1_a),pa_cf1_b=median(pa_cf1_b),pa_rh=median(pa_rh,na.rm=TRUE),pa_temp_c=median(pa_temp_c,na.rm=TRUE)),by=.(site,hour)]; x <- merge(x,unique(k,by=c("site","hour"))[,c("site","hour",st),with=FALSE],by=c("site","hour")); x[,`:=`(station=paste0("median_",site),pa_n_readings=60,pa_ab_fail=FALSE)]
arrow::write_parquet(x,file.path(M,paste0("merged_median",SFX,".parquet")))
if(SFX=="") { E <- new.env(); invisible(capture.output(sys.source("./aim1_composition/composition_data.R",E))); cm <- as.data.table(E$m)[,.(c=median(pa),ref=ref_pm25[1]),by=.(site,hour)]; j <- merge(cm,x[site!="LaCasa",.(site,hour,pa,r=ref_pm25)],by=c("site","hour"),all=TRUE)
  cat("Same hourly values as the composition work: hours there",nrow(cm),"here",x[site!="LaCasa",.N],"unmatched",j[is.na(c)|is.na(pa),.N],"largest difference",max(abs(j$c-j$pa)),"\n"); print(j[,.(hours=.N,max_diff=max(abs(c-pa))),by=site]); stopifnot(identical(j$c,j$pa),nrow(cm)==nrow(j)); fwrite(HL[order(site,station)][,.(site,monitors_within_350m=.N,kept=sum(kept),hours_all=sum(hours)),by=site][,.SD[1],by=site],file.path(M,"A_monitors.csv")) }
m <- x[site%in%S4]; m <- merge(m,s[,.(site,hour,ix)],by=c("site","hour"),all.x=TRUE); m[,`:=`(ref=ref_pm25,rh=epa_rh/100,day=as.integer(local_std_day),lhour=as.integer(format(hour+3600*OFF[site],"%H",tz="UTC")))][,week:=floor((day+3)/7)]
S <- list(`station hours with a kept monitor`=rep(TRUE,nrow(m)),`size qc 1`=m$smps_qc==1&m$ix%in%which(has&s$V>0),`size month plausible`=m$smps_month_plausible,`reference PM2.5`=!is.na(m$ref),RH=!is.na(m$rh)); kk <- rep(TRUE,nrow(m)); tab <- list()
for(n in names(S)) { kk <- kk&S[[n]]%in%TRUE; tab[[n]] <- m[kk,.(step=n,hours=.N,days_with_18h=sum(table(day)>=18)),by=site] }; tab <- rbindlist(tab); f <- m[kk]
use <- f[,.N,by=.(site,day)][N>=18][,.(days=.N),by=site]; fwrite(tab,file.path(M,paste0("A_filter_table",SFX,".csv"))); print(dcast(tab,factor(step,unique(step))~site,value.var="hours")); print(dcast(tab,factor(step,unique(step))~site,value.var="days_with_18h"))
chk <- f[site!="LaCasa"&is.finite(size_pred)]; w1 <- vapply(um,function(d) scatter(d)*sizing_eff(d),0); mine <- as.vector(N[chk$ix,]%*%w1)/s$V[chk$ix]; cat("max difference from size_pred in the merged file:",max(abs(mine-chk$size_pred)),"\n"); stopifnot(max(abs(mine-chk$size_pred))<1e-8,min(f$ref)>-20)
cat("monitors per hour used:\n"); print(f[,.(min=min(monitors),median=as.double(median(monitors)),max=max(monitors),one=mean(monitors==1)),by=site]); Nf <- N[f$ix,]; f[,ix:=NULL]; saveRDS(list(h=f,N=Nf,um=um,use=use),file.path(M,paste0("hourly_bins",SFX,".rds")))
d <- f[,.(n=.N,ref=mean(ref)),by=.(site,day)][n>=18]; cat("days with mean reference at or below 0:",d[ref<=0,.N],"\n")
