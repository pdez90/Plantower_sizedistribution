# 02_sensor_table.R: one line per outdoor sensor within 5 km, with distance, dates, hours, Plantower code
suppressPackageStartupMessages({library(data.table)}); source("./ascent_purpleair/scripts/stations.R")
d <- as.data.table(arrow::read_parquet(file.path(OUT,"output/purpleair_outdoor_5km_hourly.parquet")))
attr(d$datetime_utc,"tzone") <- attr(d$datetime_hr,"tzone") <- "UTC"
dup <- d[, .N, by=.(station, datetime_hr)][N>1]
cat("duplicate station-hours by year:\n"); print(dup[, .N, by=year(datetime_hr)])
print(head(d[dup[1:3], on=.(station,datetime_hr)][order(station,datetime_utc)], 8))
v <- fread(file.path(PA,"pms_version/rsig/rsig_versions_by_sensor.csv"), colClasses=c(sensor_index="character"))
s <- d[, .(note=trimws(note[.N]), lat=median(lat), lon=median(lon), dist_m=round(median(dist_m)), min_dist=round(min(dist_m)), max_dist=round(max(dist_m)),
  n_positions=uniqueN(paste(lat,lon)), first=min(datetime_utc), last=max(datetime_utc), hours=uniqueN(datetime_hr),
  hours_ascent=uniqueN(datetime_hr[datetime_hr>=as.POSIXct("2022-12-01",tz="UTC") & datetime_hr<as.POSIXct("2025-01-01",tz="UTC")])), by=.(site,station)]
s <- merge(s, v[, .(station=sensor_index, first_code, last_code, any_U, ever_mixed, n_changes)], by="station", all.x=TRUE)
s[, `:=`(within_100m=dist_m<=100, within_1km=dist_m<=1000)]; setorder(s, site, dist_m)
fwrite(s, file.path(OUT,"output/sensors_within_5km.csv"))
u <- s[, .(n100=sum(within_100m), n1km=sum(within_1km), n5km=.N, nearest_m=min(dist_m), first=min(first), last=max(last),
  n5km_active_2022_12_to_2024=sum(hours_ascent>0), n1km_active=sum(within_1km & hours_ascent>0)), by=site]
print(merge(data.table(site=stations$site), u, by="site", all.x=TRUE))
print(s[within_1km==TRUE | max_dist-min_dist>100, .(site,station,note,dist_m,min_dist,max_dist,first=as.Date(first),last=as.Date(last),hours,hours_ascent,first_code,last_code,any_U)], nrows=200)
cat("codes:\n"); print(s[, .N, by=.(first_code,last_code)]); cat("last timestamp overall:", format(max(d$datetime_utc)), "\n")
