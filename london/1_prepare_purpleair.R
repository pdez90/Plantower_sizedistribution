# Step 1. QUANT hourly files (Zenodo 10775692) -> London PurpleAir, reference and PurpleAir weather by hour;
# also the Manchester PurpleAirs' own weather, for the matched rerun.
# The PurpleAir "indoor" and "atmospheric" labels are swapped throughout London, so the higher of the two is used as CF=1.
suppressMessages(library(data.table)); setDTthreads(2)
s<-fread(file.path(RAW,"QUANT_SensorSystems_hourly.csv"),select=c("time","instrument","location","version","sensornumber","measurand","measurement","flag"))
s<-s[grepl("^(pa|purple)",instrument,ignore.case=TRUE)&location%in%c("London","Manchester")|instrument=="AQM389"&location=="London"]
r<-fread(file.path(RAW,"QUANT_Reference_hourly.csv"))[location=="London"]
utc<-function(x) if(inherits(x,"POSIXct")) x else as.POSIXct(x,tz="UTC",format="%Y-%m-%d %H:%M:%S")
s[,time:=utc(time)]; r[,time:=utc(time)]; stopifnot(!anyNA(s$time),!anyNA(r$time))
# ---- per monitor: both channels present under both labels, and the channels agree
d<-s[location=="London"&instrument!="AQM389"&measurand=="PM2.5"&(is.na(flag)|flag!="Error")]
w<-dcast(d,instrument+time~paste0(substr(version,1,3),sensornumber),value.var="measurement",fun.aggregate=mean,na.rm=TRUE,fill=NA_real_)
for(k in 1:2){a<-w[[paste0("atm",k)]]; b<-w[[paste0("ind",k)]]; set(w,j=paste0("c",k),value=pmax(a,b))} # missing if either label is missing
w[,`:=`(dif=abs(c1-c2),p=(c1+c2)/2)]; w[,ok:=!is.na(p)&!(dif>5&dif>.61*p)&p<1000]
W<-dcast(w[ok==TRUE],time~instrument,value.var="p"); u<-setdiff(names(W),"time"); W[,pa_med:=apply(.SD,1,median,na.rm=TRUE),.SDcols=u]
wx<-function(loc,mon=grep("^PA",unique(s$instrument),value=TRUE)){x<-dcast(s[location==loc&instrument%in%mon&measurand%in%c("RelHumidity","Temperature")&!is.na(measurement)],time~measurand,value.var="measurement",fun.aggregate=median,fill=NA_real_); setnames(x,c("RelHumidity","Temperature"),c("pa_rh","pa_temp")); x[]}
pm<-r[measurand=="PM2.5"&!is.na(measurement),.(PM2.5=mean(measurement)),by=time]
# London weather: monitor PA5 alone, to 31 Dec 2021. PA2 (from June 2021) and PA9 (from August 2021) read 100% for much of the time, and PA5 does from January 2022.
# LONDON_WEATHER=median repeats the first version, the median of the three monitors.
wL<-if(Sys.getenv("LONDON_WEATHER","PA5")=="median") wx("London") else wx("London","PA5")[time<as.POSIXct("2022-01-01",tz="UTC")]
A<-merge(merge(W,pm,by="time",all=TRUE),wL,by="time",all=TRUE)
A<-merge(A,wx("London")[,.(time,rh_median3=pa_rh,temp_median3=pa_temp)],by="time",all.x=TRUE) # weather as first used, kept only to measure the effect of the fault in steps 6 and 8
A<-merge(A,wx("London","AQM389")[,.(time,indep_rh=pa_rh,indep_temp=pa_temp)],by="time",all.x=TRUE) # AQMesh unit at the same site, for step 8
fwrite(A,"london_hourly_air.csv"); # Manchester weather: median of the monitors, without PA3 (temperature up to 17 C too high by month, and humidity that follows the outdoor sensor poorly)
# and without PA5 and PA9 from July 2022 (humidity reads 99% or more in over half of the hours).
# MANCHESTER_WEATHER=all repeats the first version; PA3temp leaves out PA3's temperature but keeps its humidity.
WA<-setnames(wx("Manchester"),c("pa_rh","pa_temp"),c("rh_all","temp_all")) # all monitors, for step 8
MW<-Sys.getenv("MANCHESTER_WEATHER","checked"); if(MW!="all") s<-s[!(location=="Manchester"&instrument=="PA3"&(measurand=="Temperature"|(MW=="checked"&measurand=="RelHumidity")))&!(location=="Manchester"&instrument%in%c("PA5","PA9")&measurand=="RelHumidity"&time>=as.POSIXct("2022-07-01",tz="UTC"))]
fwrite(merge(wx("Manchester"),WA,by="time",all=TRUE),"manchester_pa_weather.csv")
D<-A[!is.na(pa_med)&!is.na(PM2.5)&!is.na(pa_rh)&!is.na(pa_temp),.(hours=.N),by=.(day=as.IDate(time))][hours>=18]; fwrite(D,"london_complete_days.csv")
cat("London hours",nrow(A),"; PurpleAir and reference days with at least 18 hours:",nrow(D),"from",format(min(D$day)),"to",format(max(D$day)),"\n")
