source(if(file.exists("sensor_key.R")) "sensor_key.R" else "../sensor_key.R") # sensor("M001") gives the sensor number of a code; the numbers are not published
# 01_prep.R: hourly table with native size bins for one sensor per site, built like build_merged_hourly.R, plus La Casa; filter table
suppressPackageStartupMessages(library(data.table)); options(width=200)
OUT <- "./ascent_purpleair"; source(file.path(OUT,"scripts/size_helpers.R")); M <- file.path(OUT,"mechanism/output")
rd <- function(f,...) as.data.table(arrow::read_parquet(file.path(OUT,"output",f),...)); T0 <- as.POSIXct("2022-12-01",tz="UTC"); T1 <- as.POSIXct("2025-01-01",tz="UTC")
PR <- c(Rubidoux=sensor("M119"),LookRock=sensor("M168"),SouthDeKalb=sensor("M145"),LaCasa=sensor("M022")); OFF <- c(Rubidoux=-8,LookRock=-5,SouthDeKalb=-5,LaCasa=-7)
s <- rd("ascent_SMPS_L2.parquet",col_select=c("site","hour","qc_outcome","volume_concentration_um3_cm3","concentration_json"))[site%in%names(PR)]
kv <- strsplit(gsub('[{}" ]','',fifelse(is.na(s$concentration_json),"",s$concentration_json)),","); L <- data.table(i=rep(seq_along(kv),lengths(kv)),x=unlist(kv))[grepl(":",x,fixed=TRUE)]
L[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d),v=suppressWarnings(as.numeric(v)))]; source(file.path(OUT,"scripts/read_helpers.R")); L <- complete_scans(L)[d<=798.7]; ds <- sort(unique(L$d))
W <- matrix(0,nrow(s),length(ds)); W[cbind(L$i,match(L$d,ds))] <- L$v; N <- W/128; um <- ds/1000; has <- seq_len(nrow(s))%in%L$i
cat("La Casa top bin, share of qc 1 hours with a bin at/above 790 nm:",L[i%in%which(s$site=="LaCasa"&s$qc_outcome==1),any(d>790),by=i][,mean(V1)],"\n"); s[,`:=`(ix=.I,concentration_json=NULL,V=as.vector(N%*%(pi/6*um^3)))]
v <- c("site","station","hour","local_std_day","pa_n_readings","pa_cf1_a","pa_cf1_b","pa_ab_fail","pa_rh","pa_temp_c","smps_qc","smps_month_plausible","ref_pm25","epa_rh","epa_temp_c","acsm_qc","acsm_organics_STP_ug_m3","acsm_sulfate_STP_ug_m3","acsm_nitrate_STP_ug_m3","acsm_ammonium_STP_ug_m3","bc_qc","bc_flag","bc6_STP_ng_m3","size_pred")
m <- rd("merged_hourly.parquet",col_select=all_of(v))[station%in%PR]
# La Casa, same steps as build_merged_hourly.R
p <- rd("purpleair_outdoor_5km_hourly.parquet")[station==PR[["LaCasa"]]&datetime_hr>=T0&datetime_hr<T1]; p <- unique(p[order(datetime_hr,is.na(cf1_a)|is.na(cf1_b))],by="datetime_hr")
l <- p[,.(site="LaCasa",station,hour=datetime_hr,local_std_day=as.Date(datetime_hr-7*3600,tz="UTC"),pa_n_readings=n_obs,pa_cf1_a=cf1_a,pa_cf1_b=cf1_b,pa_rh=rh,pa_temp_c=temp_c)]
l[,pa_ab_fail:=abs(pa_cf1_a-pa_cf1_b)>5&abs(pa_cf1_a-pa_cf1_b)/((pa_cf1_a+pa_cf1_b)/2)>.61]
q <- s[site=="LaCasa"]; l <- merge(l,q[,.(hour,smps_qc=qc_outcome)],by="hour",all.x=TRUE)
e <- rbind(rd("epa_88101_near.parquet"),rd("epa_88502_near.parquet"))[site=="LaCasa"&aqs=="08-031-0026"&!is.na(value)]; e[,pr:=fcase(mcode%in%c(736,738),1L,default=2L)]; l <- merge(l,e[order(hour,pr,param)][,.(ref_pm25=value[1]),by=hour],by="hour",all.x=TRUE)
h <- rd("epa_RH_DP_near.parquet")[site=="LaCasa"&aqs=="08-031-0026"&param==62201&!is.na(value)]; l <- merge(l,h[order(poc)][,.(epa_rh=value[1]),by=hour],by="hour",all.x=TRUE)
h <- rd("epa_TEMP_near.parquet")[site=="LaCasa"&aqs=="08-031-0026"&param==62101&!is.na(value)]; h[grepl("Fahren",units),value:=(value-32)*5/9]; l <- merge(l,h[order(poc)][,.(epa_temp_c=value[1]),by=hour],by="hour",all.x=TRUE)
a <- rd("ascent_ACSM_L2.parquet")[site=="LaCasa"]; sp <- c("organics","sulfate","nitrate","ammonium"); a <- a[,c(list(hour=hour,acsm_qc=qc_outcome),setNames(.SD,paste0("acsm_",sp,"_STP_ug_m3"))),.SDcols=paste0(sp,"_STP_ug_m3")]; l <- merge(l,unique(a,by="hour"),by="hour",all.x=TRUE)
b <- rd("ascent_AE33_L2.parquet",col_select=c("site","hour","qc_outcome","flag","sample_count","bc_6_STP_ng_m3"))[site=="LaCasa"]; b <- unique(b[order(hour,qc_outcome,-sample_count)],by="hour")[,.(hour,bc_qc=qc_outcome,bc_flag=flag,bc6_STP_ng_m3=bc_6_STP_ng_m3)]; l <- merge(l,b,by="hour",all.x=TRUE)
pl <- merge(l[,.(hour,smps_qc,ref_pm25)],q[,.(hour,V)],by="hour")[smps_qc==1&ref_pm25>=1&is.finite(V)][,.(q=median(1.5*V/ref_pm25),r=cor(V,ref_pm25,method="spearman"),n=.N),by=.(ym=format(hour,"%Y-%m",tz="UTC"))]; pl[,ok:=q>=.4&q<=2&r>=.3]; cat("\nLa Casa size plausibility by month\n"); print(pl)
l[,ym:=format(hour,"%Y-%m",tz="UTC")][pl,smps_month_plausible:=i.ok,on="ym"][,ym:=NULL]
m <- rbind(m,l,fill=TRUE); m <- merge(m,s[,.(site,hour,ix)],by=c("site","hour"),all.x=TRUE); m[,`:=`(pa=(pa_cf1_a+pa_cf1_b)/2,ref=ref_pm25,rh=epa_rh/100,day=as.integer(local_std_day),lhour=as.integer(format(hour+3600*OFF[site],"%H",tz="UTC")))][,week:=floor((day+3)/7)]
S <- list(`sensor hours`=rep(TRUE,nrow(m)),`>= 23 readings`=m$pa_n_readings>=23,`both channels`=!is.na(m$pa),`pass A/B rule`=!m$pa_ab_fail,`size qc 1`=m$smps_qc==1&m$ix%in%which(has&s$V>0),`size month plausible`=m$smps_month_plausible,`reference PM2.5`=!is.na(m$ref),RH=!is.na(m$rh)); k <- rep(TRUE,nrow(m)); tab <- list()
for(n in names(S)) { k <- k&S[[n]]%in%TRUE; tab[[n]] <- m[k,.(step=n,hours=.N,days_with_18h=sum(table(day)>=18)),by=site] }; tab <- rbindlist(tab); f <- m[k]
use <- f[,.N,by=.(site,day)][N>=18][,.(days=.N),by=site]; fwrite(tab,file.path(M,"A_filter_table.csv")); cat("\nHours\n"); print(dcast(tab,factor(step,unique(step))~site,value.var="hours")); cat("\nDays with >= 18 of those hours\n"); print(dcast(tab,factor(step,unique(step))~site,value.var="days_with_18h")); print(use)
chk <- f[site!="LaCasa"&is.finite(size_pred)]; w1 <- vapply(um,function(d) scatter(d)*sizing_eff(d),0); mine <- as.vector(N[chk$ix,]%*%w1)/s$V[chk$ix]; cat("max difference from size_pred in the merged file:",max(abs(mine-chk$size_pred)),"\n"); stopifnot(max(abs(mine-chk$size_pred))<1e-8)
Nf <- N[f$ix,]; f[,ix:=NULL]; saveRDS(list(h=f,N=Nf,um=um,use=use),file.path(M,"hourly_bins.rds")); cat("saved",nrow(f),"hours,",length(um),"bins from",min(ds),"to",max(ds),"nm\n")
