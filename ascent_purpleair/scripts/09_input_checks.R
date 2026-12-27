source(if(file.exists("sensor_key.R")) "sensor_key.R" else "../sensor_key.R") # sensor("M001") gives the sensor number of a code; the numbers are not published
# 09_input_checks.R: check inputs before the bias analysis (size units and limits, sensor health, reference quality)
suppressPackageStartupMessages(library(data.table)); source("./ascent_purpleair/scripts/stations.R")
options(width=210); S3<-c("Rubidoux","LookRock","SouthDeKalb")
rd<-function(f,...) as.data.table(arrow::read_parquet(file.path(OUT,"output",f),...))
s<-rd("ascent_SMPS_L2.parquet")[site%in%S3]
cat("SMPS comments mentioning RH/dry:\n"); print(s[grepl("RH|dry|humid",comment,ignore.case=TRUE),.N,by=.(site,qc_outcome,comment=substr(comment,1,90))][order(site,-N)][,head(.SD,5),by=site])
g<-s[qc_outcome==1]
# parse JSON {"13.22":79.7,...}: compare the integral with the reported totals under two readings of the unit
P<-lapply(strsplit(gsub('[{}" ]','',g$concentration_json),","),function(x){k<-tstrsplit(x,":",fixed=TRUE); list(d=as.numeric(k[[1]]),v=suppressWarnings(as.numeric(k[[2]])))})
g[,nb:=sapply(P,function(z)length(z$d))][,nas:=sapply(P,function(z)sum(is.na(z$v)))][,lo:=sapply(P,function(z)min(z$d))][,hi:=sapply(P,function(z)max(z$d))]
I<-t(sapply(P,function(z){dl<-median(diff(log10(z$d))); c(dl,sum(z$v,na.rm=TRUE)*dl,sum(z$v*z$d^3,na.rm=TRUE)*pi/6*1e-9*dl,sum(z$v,na.rm=TRUE))}))
g[,`:=`(dlog=I[,1],rN=I[,2]/number_concentration_1_cm3,rV=I[,3]/volume_concentration_um3_cm3,rNraw=I[,4]/number_concentration_1_cm3)]
print(g[,.(n=.N,nb_min=min(nb),nb_max=max(nb),na_bins=sum(nas>0),dlog=median(dlog),lo5=quantile(lo,.05),lo95=quantile(lo,.95),hi5=quantile(hi,.05),hi_min=min(hi),hi95=quantile(hi,.95),N_ratio=median(rN),N05=quantile(rN,.05,na.rm=T),N95=quantile(rN,.95,na.rm=T),V_ratio=median(rV,na.rm=T),V05=quantile(rV,.05,na.rm=T),V95=quantile(rV,.95,na.rm=T),raw=median(rNraw)),by=site])
print(g[,.N,by=.(site,hi)][order(site,-N)][,head(.SD,5),by=site]); print(g[abs(rV-1)>.1,.N,by=.(site,month=format(hour,"%Y-%m"))])
cat("share of 0.1-0.84 volume in top size bins (>600 nm):\n"); print(g[,.(p=round(median(sapply(P[.I],function(z)sum((z$v*z$d^3)[z$d>600],na.rm=T)/sum(z$v*z$d^3,na.rm=T))),3)),by=site])
# PurpleAir and reference by month
p<-rd("purpleair_outdoor_5km_hourly.parquet")[site%in%S3&dist_m<=400&datetime_hr>=as.POSIXct("2023-07-01",tz="UTC")&datetime_hr<as.POSIXct("2025-01-01",tz="UTC")]; p[,`:=`(pa=(cf1_a+cf1_b)/2,m=format(datetime_hr,"%Y-%m",tz="UTC"))]
e<-rbind(rd("epa_88101_near.parquet"),rd("epa_88502_near.parquet"))[aqs%in%c("06-065-8001","47-009-0101","13-089-0002")&!is.na(value)]
print(e[hour>=as.POSIXct("2023-07-01",tz="UTC")&hour<as.POSIXct("2025-01-01",tz="UTC"),.(n=.N,n_h=uniqueN(hour),min=min(value),neg=mean(value<0),lt1=mean(value<1),med=median(value),p95=quantile(value,.95),max=max(value),integer=mean(value==round(value)),q=paste(head(names(sort(-table(qual))),4),collapse="|")),by=.(site,aqs,param,poc,mcode,method=substr(method,1,75))])
r<-e[param==88101&poc<20|param==88502,.(ref=value[1]),by=.(site,hour)]; p<-merge(p,r,by.x=c("site","datetime_hr"),by.y=c("site","hour"),all.x=TRUE)
sel<-c(sensor("M119"),sensor("M168"),sensor("M145"),sensor("M066"),sensor("M173"))
print(p[station%in%sel,.(n=.N,nAB=sum(!is.na(pa)),medA=round(median(cf1_a,na.rm=T),1),medB=round(median(cf1_b,na.rm=T),1),ABfail=round(mean(abs(cf1_a-cf1_b)>5&abs(cf1_a-cf1_b)/pa>.61,na.rm=T),3),zero=round(mean(cf1_a==0|cf1_b==0,na.rm=T),3),ident=round(mean(diff(cf1_a)==0,na.rm=T),3),r=round(cor(pa,ref,use="pair",method="spearman"),2),ratio=round(median(pa/ref,na.rm=T),2),ref=median(ref,na.rm=T),cf1eqatm=round(mean(cf1_a==atm_a,na.rm=T),2),cf1_atm_hi=round(median((cf1_a/atm_a)[atm_a>40],na.rm=T),2),rhNA=sum(is.na(rh))),by=.(site,station,m)][order(site,station,m)],nrows=120)
print(p[,.(note=trimws(note[1]),n=.N,rmed=round(median(pa/ref,na.rm=T),2),r=round(cor(pa,ref,use="pair",method="spearman"),2),ABfail=round(mean(abs(cf1_a-cf1_b)>5&abs(cf1_a-cf1_b)/pa>.61,na.rm=T),3)),by=.(site,station,dist_m=round(dist_m))][order(site,dist_m)],nrows=60)
