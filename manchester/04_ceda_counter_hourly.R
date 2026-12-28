# Hourly standalone-counter (CPC) number concentration by counter serial number, from the CEDA NetCDF files.
suppressMessages({library(data.table); library(ncdf4)})
a <- commandArgs(trailingOnly = TRUE)
if (!exists("CEDA")) CEDA <- a[1]
if (!exists("OUT")) OUT <- if (length(a) >= 2) a[2] else "."
fs <- sort(list.files(file.path(CEDA, "OSCA_MAQS_CPC_aerosol_conc"), pattern = "\\.nc$", recursive = TRUE, full.names = TRUE))
fs <- fs[!grepl("oldfiles", fs, ignore.case = TRUE)]
v <- "number_concentration_of_ambient_aerosol_particles_in_air"
A <- rbindlist(lapply(fs, function(f) {
  d <- nc_open(f); on.exit(nc_close(d))
  q <- as.integer(ncvar_get(d, paste0("qc_flag_", v))); q[is.na(q)] <- -1L
  data.table(t = as.numeric(ncvar_get(d, "time")), n = as.numeric(ncvar_get(d, v)), q = q,
             serial = as.character(ncatt_get(d, 0, "instrument_serial_number")$value))
}))
A <- A[q == 1 & !is.na(n) & n > 0]
A[, time := as.POSIXct(floor(t / 3600) * 3600, origin = "1970-01-01", tz = "UTC")]
# Two files hold the same month for the 3772 in October and November 2022, so a minute can appear twice, always with the same value.
# Each minute counts once, and an hour needs at least 45 different minutes.
stopifnot(A[, uniqueN(n), by = .(serial, t)][V1 > 1, .N] == 0)
A <- unique(A, by = c("serial", "t"))
H <- A[, .(cpc = mean(n), nmin = .N), by = .(serial, time)][nmin >= 45]
setorder(H, serial, time)
fwrite(H, file.path(OUT, "manchester_cpc_hourly.csv"), dateTimeAs = "write.csv")
print(H[, .(hours = .N, start = min(time), end = max(time), median = median(cpc)), by = serial])
