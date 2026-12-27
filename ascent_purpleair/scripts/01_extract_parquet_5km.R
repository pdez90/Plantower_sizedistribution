source(if(file.exists("sensor_key.R")) "sensor_key.R" else "../sensor_key.R") # sensor("M001") gives the sensor number of a code; the numbers are not published
# 01_extract_parquet_5km.R
# Pull every hourly parquet row inside a 5 km bounding box of an ASCENT station, then trim to
# 5 km by haversine. DuckDB reads only the needed columns and pushes the lat/lon filter down.
# The parquet is opened read-only; duckdb temp files go to our own folder.
library(DBI); library(data.table)
source("./ascent_purpleair/scripts/stations.R")
con <- dbConnect(duckdb::duckdb())
dbExecute(con, "SET threads=6"); dbExecute(con, "SET memory_limit='16GB'")
dir.create(file.path(OUT,"downloads/duck_tmp"), FALSE)
dbExecute(con, sprintf("SET temp_directory='%s/downloads/duck_tmp'", OUT))
box <- paste(sprintf('("LATITUDE(deg)" BETWEEN %f AND %f AND "LONGITUDE(deg)" BETWEEN %f AND %f)',
  stations$lat-stations$dlat, stations$lat+stations$dlat, stations$lon-stations$dlon, stations$lon+stations$dlon), collapse=" OR ")
q <- sprintf('SELECT datetime_utc, station, NOTE AS note, region, "LATITUDE(deg)" AS lat, "LONGITUDE(deg)" AS lon,
  "COUNT(-)" AS n_obs, "pm25_atm_a_hourly(ug/m3)_pm25_atm_a" AS atm_a, "pm25_atm_b_hourly(ug/m3)_pm25_atm_b" AS atm_b,
  "pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a" AS cf1_a, "pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b" AS cf1_b,
  "humidity_hourly(%%)_humidity" AS rh, "temperature_hourly(C)_temperature" AS temp_c,
  "pressure_hourly(hPa)_pressure" AS pres_hpa, datetime_hr FROM read_parquet(\'%s\') WHERE %s OR station = \'%s\'', PARQ, box, sensor("M016"))
t0 <- Sys.time(); d <- as.data.table(dbGetQuery(con, q)); print(Sys.time()-t0)
cat("rows in boxes incl. duplicates:", nrow(d), "\n")
n0 <- nrow(d); d <- unique(d); cat("exact duplicate rows removed:", n0-nrow(d), " left:", nrow(d), "\n")
# assign station (boxes are far apart, so each row belongs to one station)
for (i in seq_len(nrow(stations))) { s <- stations[i,]
  d[abs(lat-s$lat)<=s$dlat+1e-9 & abs(lon-s$lon)<=s$dlon+1e-9, `:=`(site=s$site, dist_m=hav(s$lat,s$lon,lat,lon))] }
# One sensor in Houston sits 18.6 km from the ASCENT Houston (Liberty) coordinates: keep it, labelled by its distance
d[station==sensor("M016"), `:=`(site='Houston', dist_m=hav(30.0966,-94.79,lat,lon))]
d <- d[dist_m <= 5000 | station==sensor("M016")]
cat("rows within 5 km:", nrow(d), "\n")
cat("station-hours still duplicated after removing exact copies:", d[, .N, by=.(station, datetime_hr)][N>1, .N], "\n")
arrow::write_parquet(d, file.path(OUT,"output/purpleair_outdoor_5km_hourly.parquet"))
dbDisconnect(con, shutdown=TRUE)
