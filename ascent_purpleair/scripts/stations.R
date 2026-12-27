# stations.R: ASCENT station coordinates (South DeKalb corrected to ASCENT's own metadata), paths and helpers shared by all scripts
stations <- data.frame(
  site = c("CheekaPeak","DeltaJunction","Houston","JoshuaTree","LaCasa","Lawrenceville","LookRock",
           "LosAngeles","QueensCollege","Rubidoux","SouthDeKalb","Yellowstone"),
  lat = c(48.29786,63.88112,30.0966,34.06957,39.7794,40.46542,35.63348,34.010283,40.73614,33.99945,33.6878,44.565217),
  lon = c(-124.62491,-145.75136,-94.79,-116.38893,-105.00523,-79.960757,-83.941606,-118.068611,-73.82153,-117.41583,-84.2905,-110.400996))
PA   <- "inputs/PurpleAir_EPA"                      # READ-ONLY
OUT  <- "./ascent_purpleair"
PARQ <- file.path(PA, "outdoor_with_gee_hourly_UTC.parquet")
# great-circle distance in metres (haversine, R = 6371008.8 m)
hav <- function(lat1, lon1, lat2, lon2) { r <- pi/180
  a <- sin((lat2-lat1)*r/2)^2 + cos(lat1*r)*cos(lat2*r)*sin((lon2-lon1)*r/2)^2
  2*6371008.8*asin(pmin(1, sqrt(a))) }
# bounding-box half-widths for a radius in metres (padded 2%)
stations$dlat <- 5100/111195
stations$dlon <- 5100/(111195*cos(stations$lat*pi/180))
