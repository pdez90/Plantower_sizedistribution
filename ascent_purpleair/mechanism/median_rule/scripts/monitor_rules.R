source(if(file.exists("sensor_key.R")) "sensor_key.R" else "../sensor_key.R") # sensor("M001") gives the sensor number of a code; the numbers are not published
# monitor_rules.R (M): station-hour table (size, reference, weather, chemistry) and PurpleAir monitor-hours for six stations, shared by the M scripts.
# Rebuilt from the same parquet files and with the same steps as build_merged_hourly.R and 01_prep.R; checked against both. Reads only.
suppressPackageStartupMessages({library(data.table);library(parallel)}); options(width=230); setDTthreads(4)
OUT <- "./ascent_purpleair"; source(file.path(OUT,"scripts/size_helpers.R")); source(file.path(OUT,"scripts/stations.R")); source(file.path(OUT,"mechanism/median_rule/scripts/response_shared.R"))
MO <- function(f) file.path(OUT,"mechanism/median_rule/output",f); rd <- function(f,...) as.data.table(arrow::read_parquet(file.path(OUT,"output",f),...)); rnd <- function(d,k=2) as.data.table(lapply(d,function(v) if(is.numeric(v)) round(v,k) else v)); q95 <- function(x) quantile(x,c(.025,.975),na.rm=TRUE,names=FALSE)
S4 <- c("Rubidoux","LookRock","SouthDeKalb","LaCasa"); S6 <- c(S4,"QueensCollege","Lawrenceville"); NAMES <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",LaCasa="La Casa",QueensCollege="Queens College",Lawrenceville="Lawrenceville")
DES <- c(Rubidoux=sensor("M119"),LookRock=sensor("M168"),SouthDeKalb=sensor("M145"),LaCasa=sensor("M022"),QueensCollege=sensor("M004"),Lawrenceville=sensor("M179"))
AQS <- c(Rubidoux="06-065-8001",LookRock="47-009-0101",SouthDeKalb="13-089-0002",LaCasa="08-031-0026",QueensCollege="36-081-0124",Lawrenceville="42-003-0008"); OFF <- c(Rubidoux=-8,LookRock=-5,SouthDeKalb=-5,LaCasa=-7,QueensCollege=-5,Lawrenceville=-5)
T0 <- as.POSIXct("2022-12-01",tz="UTC"); T1 <- as.POSIXct("2025-01-01",tz="UTC")
source(file.path(OUT,"scripts/read_helpers.R")); source(file.path(OUT,"scripts/cached.R"))
station_hours <- function() cached(MO("M_station_hours.rds"),c(file.path(OUT,"output",paste0(c("ascent_SMPS_L2","epa_88101_near","epa_88502_near","epa_RH_DP_near","epa_TEMP_near","ascent_ACSM_L2","ascent_AE33_L2","merged_hourly","purpleair_outdoor_5km_hourly"),".parquet")),sensor_key_file()),
  file.path(OUT,c("scripts/size_helpers.R","scripts/stations.R","scripts/read_helpers.R","mechanism/median_rule/scripts/response_shared.R","mechanism/median_rule/scripts/response_curves.R","mechanism/median_rule/scripts/monitor_rules.R")),make_station_hours)
make_station_hours <- function() {
  s <- rd("ascent_SMPS_L2.parquet",col_select=c("site","hour","qc_outcome","concentration_json"))[site%in%S6&hour>=T0&hour<T1]; kv <- strsplit(gsub('[{}" ]','',fifelse(is.na(s$concentration_json),"",s$concentration_json)),",")
  L <- data.table(i=rep(seq_along(kv),lengths(kv)),x=unlist(kv))[grepl(":",x,fixed=TRUE)]; L[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d),v=suppressWarnings(as.numeric(v)))]; L <- complete_scans(L)[d<=798.7]; ds <- sort(unique(L$d)); um <- ds/1000
  W <- matrix(0,nrow(s),length(ds)); W[cbind(L$i,match(L$d,ds))] <- L$v; VV <- sweep(W/128,2,pi/6*um^3,`*`); vol <- rowSums(VV); has <- seq_len(nrow(s))%in%L$i; k <- um>=.1
  sz <- data.table(site=s$site,hour=s$hour,smps_qc=s$qc_outcome,has,vol,sig=as.vector(VV%*%response_shared(um,"fig5")),smd=1000*rowSums(VV[,k])/as.vector(VV[,k]%*%(1/um[k]))); sz[,V3:=sig/vol]; sz <- unique(sz[order(site,hour,smps_qc)],by=c("site","hour"))
  fr <- CJ(site=S6,hour=seq(T0,T1-3600,by=3600),sorted=FALSE)
  e <- rbind(rd("epa_88101_near.parquet"),rd("epa_88502_near.parquet"))[site%in%S6&aqs==AQS[site]&!is.na(value)]; e[,pr:=fcase(mcode%in%c(736,738),1L,default=2L)]; ref <- e[order(site,hour,pr,param)][,.(ref=value[1]),by=.(site,hour)]
  mt <- function(f,par,nm) { m <- rd(f)[site%in%S6&param==par&!is.na(value)&hour>=T0-86400&hour<T1]; b <- m[,.(n=uniqueN(hour),d=dist_m[1]),by=.(site,aqs)][n>5000][order(site,d)][,.SD[1],by=site]; m <- merge(m,b[,.(site,aqs)],by=c("site","aqs")); if(par==62101) m[grepl("Fahren",units),value:=(value-32)*5/9]; setnames(m[order(poc)][,.(v=value[1]),by=.(site,hour)],"v",nm) }
  a <- rd("ascent_ACSM_L2.parquet")[site%in%S6]; a <- unique(a,by=c("site","hour"))[,.(site,hour,acsm_qc=qc_outcome,org=organics_STP_ug_m3,so4=sulfate_STP_ug_m3,no3=nitrate_STP_ug_m3,nh4=ammonium_STP_ug_m3)]
  b <- rd("ascent_AE33_L2.parquet",col_select=c("site","hour","qc_outcome","flag","sample_count","bc_6_STP_ng_m3"))[site%in%S6]; b <- unique(b[order(site,hour,qc_outcome,-sample_count)],by=c("site","hour"))[,.(site,hour,bc=fifelse(qc_outcome%in%1|(qc_outcome%in%3&flag%in%"644A"),bc_6_STP_ng_m3/1000,NA_real_))]
  for(d in list(sz,ref,mt("epa_RH_DP_near.parquet",62201,"rh"),mt("epa_TEMP_near.parquet",62101,"tc"),a,b)) fr <- merge(fr,d,by=c("site","hour"),all.x=TRUE)
  fr[,`:=`(day=as.integer(as.Date(hour+3600*OFF[site],tz="UTC")),rh=rh/100,ym=format(hour,"%Y-%m",tz="UTC"))][,week:=floor((day+3)/7)]
  # month plausibility: the flags already used; months without one get the same rule on all station hours
  z <- rd("merged_hourly.parquet",col_select=c("site","hour","smps_month_plausible"))[!is.na(smps_month_plausible)]; z <- unique(z[,.(site,ym=format(hour,"%Y-%m",tz="UTC"),flag=smps_month_plausible)])
  lc <- fr[site=="LaCasa"&hour%in%rd("purpleair_outdoor_5km_hourly.parquet",col_select=c("station","datetime_hr"))[station==sensor("M022"),datetime_hr]&smps_qc==1&ref>=1&has][,.(site="LaCasa",flag={q<-median(1.5*vol/ref);q>=.4&q<=2&cor(vol,ref,method="spearman")>=.3}),by=ym]; z <- rbind(z,lc,use.names=TRUE); stopifnot(!anyDuplicated(z,by=c("site","ym")))
  al <- fr[smps_qc==1&ref>=1&has==TRUE,.(q=median(1.5*vol/ref),r=cor(vol,ref,method="spearman"),n=.N),by=.(site,ym)][,all:=q>=.4&q<=2&r>=.3]; z <- merge(z,al,by=c("site","ym"),all=TRUE); cat("months whose flag differs when every station hour is used:\n"); print(z[flag!=all|is.na(flag)]); z[,plaus:=fifelse(is.na(flag),all,flag)]
  fr <- merge(fr,z[,.(site,ym,plaus)],by=c("site","ym"),all.x=TRUE); g <- fr$acsm_qc%in%1; for(v in c("org","so4","no3","nh4")) set(fr,j=v,value=fifelse(g,pmax(fr[[v]],0),NA_real_)); fr[,bc:=pmax(bc,0)][,chem:=org+so4+no3+nh4+bc]
  fr[,size_ok:=smps_qc%in%1&has%in%TRUE&vol>0]; fr }
# monitor-hours in the window; ok = readings, both channels, hourly A/B rule; fail = share of hours failing that rule; healthy = fail <= 10%
monitor_hours <- function(R=5000) { p <- rd("purpleair_outdoor_5km_hourly.parquet")[site%in%S6&dist_m<=R]; p <- unique(p[order(station,datetime_hr,is.na(cf1_a)|is.na(cf1_b))],by=c("station","datetime_hr"))
  p[,`:=`(hour=datetime_hr,pa=(cf1_a+cf1_b)/2)][,ab_fail:=abs(cf1_a-cf1_b)>5&abs(cf1_a-cf1_b)/pa>.61][,`:=`(both=!is.na(pa),reads=n_obs>=23)]; p[,ok:=both&reads&!(ab_fail%in%TRUE)]; attr(p$hour,"tzone") <- "UTC"
  p[,day:=as.integer(as.Date(hour+3600*OFF[site],tz="UTC"))][] }
health <- function(p) p[both&reads,.(hours=.N,failed=sum(ab_fail%in%TRUE),fail=mean(ab_fail%in%TRUE)),by=.(site,station)][,healthy:=fail<=.10][]
full <- function(d) d[size_ok&plaus%in%TRUE&!is.na(ref)&!is.na(rh)]
to_daily <- function(d,minh=18) d[,.(n=.N,week=week[1],pa=mean(pa),ref=mean(ref),rh=mean(rh),V3=mean(V3),smd=mean(smd),vol=mean(vol),sig=mean(sig)),by=.(site,day)][n>=minh][,ratio:=pa/ref][]
