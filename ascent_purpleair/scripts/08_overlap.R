# 08_overlap.R: count hours where PurpleAir, ASCENT size, reference PM2.5 (and composition) all exist
suppressPackageStartupMessages(library(data.table)); source("./ascent_purpleair/scripts/stations.R")
rd <- function(f,...) as.data.table(arrow::read_parquet(file.path(OUT,"output",f),...)); hr <- function(x) as.integer(as.numeric(x)/3600)  # integer UTC hour
fst <- function(x) if (all(is.na(x))) x[1] else x[!is.na(x)][1]
## PurpleAir: one row per sensor-hour (some 2018-2021 hours had A and B on two rows)
p <- rd("purpleair_outdoor_5km_hourly.parquet"); p[,h:=hr(datetime_hr)]
p <- p[h>=hr(as.POSIXct("2022-07-01",tz="UTC"))]; dupk <- p[,.N,by=.(station,h)][N>1]; cat("sensor-hours with 2 rows since 2022-07:",nrow(dupk),"\n")
p <- unique(p[order(station,h,is.na(cf1_a)|is.na(cf1_b))],by=c("station","h"))
cat("samples per hour (COUNT):"); print(quantile(p$n_obs,c(0,.01,.05,.5,.95,1),na.rm=TRUE))
p[,both:=!is.na(cf1_a)&!is.na(cf1_b)&cf1_a<=1500&cf1_b<=1500]
p[,ok:=both & !(abs(cf1_a-cf1_b)>5 & 2*abs(cf1_a-cf1_b)/(cf1_a+cf1_b)>0.7)]          # EPA A-B screen used in repo_clean
cat("sensor-hours: all",nrow(p)," both channels",sum(p$both)," pass A-B screen",sum(p$ok,na.rm=TRUE)," pass but no RH/T",p[ok==TRUE&(is.na(rh)|is.na(temp_c)),.N],"\n")
named <- "ascent"; p[,isA:=any(grepl(named,note,ignore.case=TRUE)),by=station]
tiers <- list(`100m`=quote(dist_m<=100),`1km`=quote(dist_m<=1000),`5km`=quote(dist_m<=5000),named_ASCENT=quote(isA==TRUE))
PAh <- function(t,col="ok") unique(p[eval(tiers[[t]])&get(col)==TRUE,.(site,h)])
## ASCENT
sm <- rd("ascent_SMPS_L2.parquet",col_select=c("site","hour","qc_outcome","volume_concentration_um3_cm3"))[qc_outcome==1]; sm[,h:=hr(hour)]
ac <- rd("ascent_ACSM_L2.parquet")[qc_outcome==1]; ac[,h:=hr(hour)]; ac[,tot:=organics_STP_ug_m3+sulfate_STP_ug_m3+nitrate_STP_ug_m3+ammonium_STP_ug_m3+chloride_STP_ug_m3]
bc0 <- rd("ascent_AE33_L2.parquet",col_select=c("site","hour","qc_outcome","flag","comment","bc_6_STP_ng_m3")); bc0[,h:=hr(hour)]
cat("AE33 qc=3 flags:\n"); print(bc0[qc_outcome==3,.N,by=.(site,flag)][order(-N)][1:15])
bc <- bc0[qc_outcome==1]; bcx <- bc0[qc_outcome==1|(qc_outcome==3&flag=="644A"&!is.na(bc_6_STP_ng_m3))]
xa <- unique(rd("ascent_Xact_L2.parquet",col_select=c("site","hour","qc_outcome","sample_time_min"))[qc_outcome==1]); xa[,h:=hr(hour)]; cat("Xact sample minutes:\n"); print(dcast(xa[,.N,by=.(site,sample_time_min)],site~sample_time_min,value.var="N"))
# Xact runs 60 or 240 min samples: count every hour a sample covers
xa <- xa[,.(h=h+seq_len(max(1L,round(sample_time_min/60)))-1L),by=.(site,h0=h,sample_time_min)]
## Reference: nearest monitor with >=1000 hours inside 2022-12..2024-12
e <- rbind(rd("epa_88101_near.parquet"),rd("epa_88502_near.parquet"))[!is.na(value)]; e[,h:=hr(hour)]
cat("monitors at Pico Rivera 06-037-1602 in the hourly files:",e[aqs=="06-037-1602",.N],"rows\n")
w <- e[h>=hr(as.POSIXct("2022-12-01",tz="UTC"))&h<hr(as.POSIXct("2025-01-01",tz="UTC")),.(hours=uniqueN(h),m=round(dist_m[1]),methods=paste(unique(paste0(param,"/",mcode," ",sub(" - .*","",method))),collapse="; ")),by=.(site,aqs)][hours>=1000][order(site,m)]
best <- w[,.SD[1],by=site]; print(best[,.(site,aqs,m,hours)]); fwrite(w,file.path(OUT,"output/reference_monitor_candidates.csv")); fwrite(best,file.path(OUT,"output/reference_monitor_used.csv"))
rf <- merge(e,best[,.(site,aqs)],by=c("site","aqs"))[,.(ref=value[order(param,mcode)][1]),by=.(site,h)]
met <- function(f,par) {x<-rd(f)[param==par&!is.na(value)]; x[,h:=hr(hour)]; b<-x[,.(n=uniqueN(h),m=round(dist_m[1])),by=.(site,aqs)][n>=5000][order(site,m)][,.SD[1],by=site]; list(b=b,d=merge(x,b[,.(site,aqs)],by=c("site","aqs"))[,.(v=value[1]),by=.(site,h)])}
Tm <- met("epa_TEMP_near.parquet",62101); Rh <- met("epa_RH_DP_near.parquet",62201); mm<-merge(Tm$b[,.(site,T_aqs=aqs,T_m=m)],Rh$b[,.(site,RH_aqs=aqs,RH_m=m)],by="site",all=TRUE); print(mm)
## Hour-convention test: correlate hour-to-hour changes against the reference at shifts of -3..+3 h (peak at 0 = same convention)
lagt <- function(x,y,nm){ m<-merge(setkey(x,site,h),setkey(y,site,h)); s<-intersect(unique(x$site),unique(y$site)); rbindlist(lapply(s,function(k) {a<-x[site==k]; b<-y[site==k]
  a[,d:=v-v[match(h-1L,h)]]; b[,d:=v-v[match(h-1L,h)]]; r<-sapply(-3:3,function(L){i<-match(a$h+L,b$h); suppressWarnings(cor(a$d,b$d[i],use="pairwise.complete.obs",method="spearman"))}); data.table(pair=nm,site=k,t(round(r,2)),best=(-3:3)[which.max(r)])}))}
near <- best[m<=1000,site]; pm <- p[ok==TRUE&dist_m<=1000|(ok==TRUE&isA&site!="Houston"),.(v=median((cf1_a+cf1_b)/2)),by=.(site,h)]; ptmp<-p[!is.na(temp_c)&dist_m<=1000,.(v=median(temp_c)),by=.(site,h)]
R <- rf[site%in%near,.(site,h,v=ref)]; smv<-sm[,.(site,h,v=volume_concentration_um3_cm3)]
L <- rbind(lagt(pm,copy(R),"PurpleAir vs ref"),lagt(copy(smv),copy(R),"SMPS vol vs ref"),lagt(ac[,.(site,h,v=tot)],copy(R),"ACSM vs ref"),lagt(copy(pm),copy(smv),"PurpleAir vs SMPS vol"),lagt(ptmp,Tm$d[site%in%Tm$b[m<=1000,site]],"PurpleAir temp vs EPA temp")); setnames(L,3:9,paste0("lag",-3:3)); print(L,nrows=80); fwrite(L,file.path(OUT,"output/hour_alignment_test.csv"))
## Overlap table
iso <- function(h) if(length(h)) format(as.POSIXct(h*3600,tz="UTC"),"%Y-%m-%d") else NA_character_
res<-list(); mon<-list()
for(s in stations$site) for(t in names(tiers)) { g<-function(d) unique(d[site==s,h]); A<-g(PAh(t)); A2<-g(PAh(t,"both")); S<-g(sm);C<-g(ac);B<-g(bc);BX<-g(bcx);X<-g(xa);F<-g(rf)
  o<-Reduce(intersect,list(A,S,F)); oc<-intersect(o,C); n<-uniqueN(p[site==s&eval(tiers[[t]])&ok==TRUE&h%in%S,station])
  res[[paste(s,t)]]<-data.table(site=s,distance=t,sensors_all_years=NA_integer_,sensors_with_hours_during_size=n,PA_hours_ok=length(A),size_hours=length(S),ACSM_hours=length(C),BC_hours_qc1=length(B),BC_hours_qc1_or_644A=length(BX),metal_hours=length(X),ref_hours=length(F),
   PA_size=length(intersect(A,S)),PA_size_ref=length(o),PA_size_ref_noABscreen=length(Reduce(intersect,list(A2,S,F))),PA_size_ref_ACSM=length(oc),PA_size_ref_ACSM_BC_metals=length(Reduce(intersect,list(oc,BX,X))),PA_size_ref_ACSM_epaRH_T=length(Reduce(intersect,list(oc,g(Tm$d),g(Rh$d)))),
   first3=iso(if(length(o))min(o)else NULL),last3=iso(if(length(o))max(o)else NULL),first4=iso(if(length(oc))min(oc)else NULL),last4=iso(if(length(oc))max(oc)else NULL))
  if(length(o)) mon[[paste(s,t)]]<-data.table(site=s,distance=t,month=format(as.POSIXct(o*3600,tz="UTC"),"%Y-%m"),c4=o%in%C)[,.(PA_size_ref=.N,with_ACSM=sum(c4)),by=.(site,distance,month)][order(month)] }
res<-rbindlist(res); sn<-fread(file.path(OUT,"output/sensors_within_5km.csv")); sn[,isA:=grepl(named,note,ignore.case=TRUE)]
for(t in names(tiers)){x<-sn[eval(tiers[[t]]),.N,by=site]; res[distance==t,sensors_all_years:=fcoalesce(x$N[match(site,x$site)],0L)]}
res<-merge(res,best[,.(site,ref_aqs=aqs,ref_dist_m=m)],by="site",all.x=TRUE); mon<-rbindlist(mon)
fwrite(res,file.path(OUT,"output/overlap_by_station.csv")); fwrite(mon,file.path(OUT,"output/overlap_by_month.csv"))
options(width=230); print(res[,.(site,distance,n=sensors_all_years,n2=sensors_with_hours_during_size,PA=PA_hours_ok,size=size_hours,acsm=ACSM_hours,ref=ref_hours,PS=PA_size,PSR=PA_size_ref,noAB=PA_size_ref_noABscreen,PSRC=PA_size_ref_ACSM,all=PA_size_ref_ACSM_BC_metals,met=PA_size_ref_ACSM_epaRH_T,first3,last3,first4,last4,ref_dist_m)],nrows=60)
print(dcast(mon[distance=="1km"],month~site,value.var="PA_size_ref",fill=0),nrows=60)
