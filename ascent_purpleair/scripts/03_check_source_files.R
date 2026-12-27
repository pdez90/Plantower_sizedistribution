# 03_check_source_files.R <indoor|outdoor>
# Scan the monthly source text files (atm_a) around the stations and save the station-hours found,
# to see what the outdoor parquet leaves out. Reads PurpleAir_EPA only.
suppressPackageStartupMessages({library(DBI);library(data.table)}); source("./ascent_purpleair/scripts/stations.R")
k <- commandArgs(TRUE)[1]; con <- dbConnect(duckdb::duckdb()); dbExecute(con,"SET threads=5"); dbExecute(con,"SET memory_limit='8GB'")
# only the ASCENT validated window and 2025, except indoor (small): all years
fs <- list.files(PA, sprintf("^20[0-9]{2}_[0-9]{2}_purpleair_conus_%s_pm25_atm_a.txt$",k), full.names=TRUE)
fs <- fs[file.size(fs)>0]; if (k=="outdoor") fs <- fs[basename(fs)>="2022_12"]
box <- paste(sprintf('("LATITUDE(deg)" BETWEEN %f AND %f AND "LONGITUDE(deg)" BETWEEN %f AND %f)',stations$lat-stations$dlat,stations$lat+stations$dlat,stations$lon-stations$dlon,stations$lon+stations$dlon),collapse=" OR ")
q <- sprintf("SELECT * FROM read_csv([%s], delim='\t', header=true, quote='', ignore_errors=true, union_by_name=true,
 types={'Timestamp(UTC)':'VARCHAR','LONGITUDE(deg)':'DOUBLE','LATITUDE(deg)':'DOUBLE','STATION(-)':'VARCHAR'}) WHERE %s", paste0("'",fs,"'",collapse=","), box)
t0<-Sys.time(); d <- as.data.table(dbGetQuery(con,q)); cat(k,"files:",length(fs),"rows:",nrow(d),"\n"); print(Sys.time()-t0)
setnames(d,c("Timestamp(UTC)","LONGITUDE(deg)","LATITUDE(deg)","STATION(-)"),c("ts","lon","lat","station")); setnames(d,grep("^pm25",names(d),value=TRUE),"atm_a")
for(i in seq_len(nrow(stations))){s<-stations[i,]; d[abs(lat-s$lat)<=s$dlat+1e-9&abs(lon-s$lon)<=s$dlon+1e-9,`:=`(site=s$site,dist_m=hav(s$lat,s$lon,lat,lon))]}
d<-unique(d[dist_m<=5000]); d[,datetime_hr:=as.POSIXct(substr(ts,1,13),format="%Y-%m-%dT%H",tz="UTC")]
arrow::write_parquet(d,file.path(OUT,sprintf("output/source_%s_atm_a_5km.parquet",k)))
print(d[,.(sensors=uniqueN(station),hours=.N,first=min(ts),last=max(ts),nearest=round(min(dist_m)),n1km=uniqueN(station[dist_m<=1000]),n100=uniqueN(station[dist_m<=100])),by=site])
