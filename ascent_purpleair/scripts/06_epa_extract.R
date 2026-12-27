# 06_epa_extract.R <param file code>: hourly EPA AQS rows from monitors within 60 km of a station (Delta Junction: 200 km)
suppressPackageStartupMessages(library(data.table)); source("./ascent_purpleair/scripts/stations.R")
p <- commandArgs(TRUE)[1]; r <- rbindlist(lapply(2022:2025,function(y){
  f <- file.path(OUT,sprintf("downloads/epa_aqs/hourly_%s_%d.zip",p,y))
  d <- fread(cmd=sprintf("unzip -p '%s'",f),select=c("State Code","County Code","Site Num","Parameter Code","POC","Latitude","Longitude","Date GMT","Time GMT","Sample Measurement","Units of Measure","Qualifier","Method Code","Method Name"),colClasses=c("State Code"="character","County Code"="character","Site Num"="character"),nThread=3)
  setnames(d,c("st","co","sn","param","poc","lat","lon","date","time","value","units","qual","mcode","method"))
  rbindlist(lapply(seq_len(nrow(stations)),function(i){s<-stations[i,]; rad<-if(s$site=="DeltaJunction") 2e5 else 6e4
    x<-d[abs(lat-s$lat)<rad/111000 & abs(lon-s$lon)<rad/(111000*cos(s$lat*pi/180))]; if(!nrow(x)) return(NULL)
    x[,`:=`(site=s$site,dist_m=hav(s$lat,s$lon,lat,lon))]; x[dist_m<=rad]}))}))
r[,aqs:=paste(st,co,sn,sep="-")][,hour:=as.POSIXct(paste(date,time),format="%Y-%m-%d %H:%M",tz="UTC")]
arrow::write_parquet(r,file.path(OUT,sprintf("output/epa_%s_near.parquet",p))); cat(p,nrow(r),"rows\n")
print(r[,.(km=round(dist_m[1]/1000,2),n=uniqueN(hour),first=min(date),last=max(date)),by=.(site,aqs,param,poc,mcode,method=substr(method,1,60))][order(site,param,km)][,head(.SD,5),by=.(site,param)],nrows=200)
