# 03b: (a) does the parquet miss outdoor station-hours the source text files have? (b) sensors named ASCENT anywhere
suppressPackageStartupMessages({library(DBI);library(data.table)}); source("./ascent_purpleair/scripts/stations.R")
d <- as.data.table(arrow::read_parquet(file.path(OUT,"output/purpleair_outdoor_5km_hourly.parquet"))); s <- as.data.table(arrow::read_parquet(file.path(OUT,"output/source_outdoor_atm_a_5km.parquet")))
hr <- function(x) format(x,"%Y%m%d%H",tz="UTC")
p <- unique(d[datetime_hr>=as.POSIXct("2022-12-01",tz="UTC"),.(site,station,h=hr(datetime_hr))]); s2 <- unique(s[!is.na(atm_a),.(site,station,h=hr(datetime_hr))])
m <- merge(p[,inp:=1L],s2[,ins:=1L],by=c("site","station","h"),all=TRUE)
print(m[,.(both=sum(!is.na(inp)&!is.na(ins)),source_only=sum(is.na(inp)),parquet_only=sum(is.na(ins)),sensors_source_only=uniqueN(setdiff(station[!is.na(ins)],station[!is.na(inp)]))),by=site])
con <- dbConnect(duckdb::duckdb()); dbExecute(con,"SET threads=6")
fs <- c(outer(c("indoor","outdoor"),c("2023_08","2024_02","2024_09","2025_03","2025_08"),function(k,y) sprintf("%s/%s_purpleair_conus_%s_pm25_atm_a.txt",PA,y,k)))
q <- function(w) as.data.table(dbGetQuery(con,sprintf("SELECT regexp_extract(filename,'(indoor|outdoor)') io, \"STATION(-)\" station, trim(NOTE) note, round(median(\"LATITUDE(deg)\"),4) lat, round(median(\"LONGITUDE(deg)\"),4) lon, min(\"Timestamp(UTC)\") t0, max(\"Timestamp(UTC)\") t1, count(*) n FROM read_csv([%s],delim='\t',header=true,quote='',ignore_errors=true,union_by_name=true,filename=true,types={'Timestamp(UTC)':'VARCHAR','STATION(-)':'VARCHAR'}) GROUP BY ALL HAVING %s",paste0("'",fs,"'",collapse=","),w)))
a <- q("true"); cat("lat range in CONUS files:",range(a$lat),"\n")
print(a[grepl("ascent",note,ignore.case=TRUE)][order(note)],nrows=60)
for(k in c("Houston","DeltaJunction","SouthDeKalb")){st<-stations[stations$site==k,]; a[,km:=hav(st$lat,st$lon,lat,lon)/1000]; cat("nearest to",k,"\n"); print(head(a[order(km)],4))}
