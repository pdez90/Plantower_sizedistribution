# 01_prepare.R: the paper's station-days, their SMPS hours, composition, AE33 absorption and humidity for every hour. Reads Plantower_size only.
source("scripts/config.R"); rp <- function(f,...) as.data.table(arrow::read_parquet(file.path(PAPER,f),...))
m <- rp("ascent_purpleair/output/merged_hourly.parquet",col_select=c("site","station","hour","local_std_day","pa_n_readings","pa_cf1_a","pa_cf1_b","pa_ab_fail","pa_rh","pa_temp_c","smps_qc","smps_month_plausible","smps_stp_factor","size_pred","ref_pm25","epa_rh","epa_temp_c","acsm_qc","acsm_organics_STP_ug_m3","acsm_sulfate_STP_ug_m3","acsm_nitrate_STP_ug_m3","acsm_ammonium_STP_ug_m3","acsm_chloride_STP_ug_m3","bc_qc","bc_flag","bc5_STP_ng_m3","bc6_STP_ng_m3"))[site%in%S5]
m[,`:=`(pa=(pa_cf1_a+pa_cf1_b)/2,day=as.integer(local_std_day))]
hl <- m[pa_n_readings>=23&!is.na(pa),.(fail=mean(pa_ab_fail%in%TRUE)),by=.(site,station)]
k <- m[pa_n_readings>=23&!is.na(pa)&!(pa_ab_fail%in%TRUE)][hl[fail<=.10,.(site,station)],on=.(site,station),nomatch=0]
nn <- function(v,g) fifelse(g,pmax(v,0),NA_real_)
f1 <- function(v) { v <- v[!is.na(v)]; if(length(v)) v[1] else NA_real_ }
h <- k[,.(pa=median(pa),rh_in=median(pa_rh,na.rm=TRUE)/100,tc_in=median(pa_temp_c,na.rm=TRUE),ref=ref_pm25[1]),by=.(site,hour,day)]
# station variables do not depend on the monitor: one row per station-hour, taken from all rows
g <- unique(m[,.(site,hour,day,smps_qc,smps_month_plausible,smps_stp_factor,size_pred,epa_rh,epa_tc=epa_temp_c,ag=acsm_qc%in%1,acsm_organics_STP_ug_m3,acsm_sulfate_STP_ug_m3,acsm_nitrate_STP_ug_m3,acsm_ammonium_STP_ug_m3,acsm_chloride_STP_ug_m3,bg=bc_qc%in%1|(bc_qc%in%3&bc_flag%in%"644A"),bc5_STP_ng_m3,bc6_STP_ng_m3)],by=c("site","hour"))
g <- g[,.(site,hour,day,smps_qc,smps_month_plausible,stp=smps_stp_factor,size_pred,rh_out=epa_rh,tc_out=epa_tc,org=nn(acsm_organics_STP_ug_m3,ag),so4=nn(acsm_sulfate_STP_ug_m3,ag),no3=nn(acsm_nitrate_STP_ug_m3,ag),nh4=nn(acsm_ammonium_STP_ug_m3,ag),chl=nn(acsm_chloride_STP_ug_m3,ag),bc=nn(bc6_STP_ng_m3/1000,bg),ebc660=nn(bc5_STP_ng_m3/1000,bg))]
if(g[,max(rh_out,na.rm=TRUE)]>1.5) g[,rh_out:=rh_out/100]
## station-days: connect_days.csv for three stations; the same rule for the other two
C <- fread(file.path(PAPER,"aim1_composition/output/connect_days.csv")); DI <- fread(file.path(PAPER,"aim1_composition/output/daily_input.csv"))
# the paper joins size only for hours in which a kept PurpleAir exists (merged file, filtered m)
kh <- unique(k[,.(site,hour)]); z <- g[kh,on=.(site,hour)][smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0&!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC"))]
nz <- z[,.(hz=.N),by=.(site,day)][hz>=18]; D <- merge(DI,nz,by=c("site","day")); stopifnot(nrow(D[site%in%S3])==533,D[site%in%S3][C,on=.(site,day)][,max(abs(ref-i.ref))]<1e-9)
D[,`:=`(lp=log(pa),ly=log(ref),lr=log(pa)-log(ref),mon=format(as.Date(day,origin="1970-01-01"),"%Y-%m"),week=floor((day+3)/7))]; print(D[,.(days=.N,weeks=uniqueN(week),months=uniqueN(mon)),by=site])
## SMPS bins for these hours
z <- z[D[,.(site,day)],on=.(site,day),nomatch=0]; s <- rp("ascent_purpleair/output/ascent_SMPS_L2.parquet",col_select=c("site","hour","concentration_json"))[site%in%S5]; s <- s[z[,.(site,hour)],on=.(site,hour)]; stopifnot(!anyNA(s$concentration_json),nrow(s)==nrow(z))
kv <- strsplit(gsub('[{}" ]','',s$concentration_json),","); X <- data.table(i=rep(seq_along(kv),lengths(kv)),x=unlist(kv)); X[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d)/1000,v=suppressWarnings(as.numeric(v)))]; source(file.path(PAPER,"ascent_purpleair/scripts/read_helpers.R")); X <- complete_scans(X,1000)[d<=.7987]; stopifnot(uniqueN(X$i)==nrow(z))
um <- sort(unique(X$d)); N <- matrix(0,nrow(z),length(um)); N[cbind(X$i,match(X$d,um))] <- X$v/128                  # number per bin (128 channels per decade), sample conditions
setcolorder(z,c("site","hour","day")); z[,row:=.I]; h1 <- h[,.(site,hour,pa_h=pa,rh_in,tc_in,ref_h=fifelse(!is.na(pa)&!is.na(ref)&is.finite(rh_in)&is.finite(tc_in),ref,NA_real_))]; z <- merge(z,h1,by=c("site","hour"),all.x=TRUE)[order(row)]; stopifnot(identical(z$row,seq_len(nrow(N))))
## missing hours: mean of the day's valid hours (all hours of the day, not only SMPS hours)
fill <- function(v,src) { a <- src[,.(site,day,x=get(v))][,.(x=mean(x,na.rm=TRUE)),by=.(site,day)]; a$x[!is.finite(a$x)] <- NA; b <- a[z[,.(site,day)],on=.(site,day)]$x; o <- is.na(z[[v]]); set(z,which(o),v,b[o]); invisible(o) }
FL <- list(acsm=fill("org",g)); for(v in c("so4","no3","nh4","chl")) invisible(fill(v,g)); FL$bc <- fill("bc",g); FL$ebc660 <- fill("ebc660",g); hh <- h[,.(site,day,rh_in,tc_in)]; FL$rh_in <- fill("rh_in",hh); fill("tc_in",hh); FL$rh_out <- fill("rh_out",g); fill("tc_out",g); FL$stp <- fill("stp",g)
cat("\nShare of SMPS hours filled with the day's mean\n"); print(cbind(z[,.(hours=.N),by=site],round(sapply(FL,function(f) tapply(f,z$site,mean)[z[,unique(site)]]),3)))
z[is.na(chl),chl:=0]; miss <- z[,.(no_bc=all(is.na(bc)),no_acsm=all(is.na(org)),no_rh=all(is.na(rh_in)),no_out=all(is.na(rh_out))),by=.(site,day)]; cat("\nDays without any value\n"); print(miss[,lapply(.SD,sum),by=site,.SDcols=-"day"])
saveRDS(list(D=D,z=z,N=N,um=um,miss=miss),L("hours.rds")); fwrite(cbind(z[,.(hours=.N),by=site],round(sapply(FL,function(f) tapply(f,z$site,mean)[z[,unique(site)]]),4)),O("0_filled_hours.csv"))
