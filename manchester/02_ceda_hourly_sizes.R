# Hourly SMPS and FIDAS size tables from the CEDA NetCDF files.
suppressMessages({library(data.table); library(ncdf4)})
a <- commandArgs(trailingOnly = TRUE)
if (!exists("CEDA")) CEDA <- a[1]
if (!exists("OUT")) OUT <- if (length(a) >= 2) a[2] else "."
t0 <- as.numeric(as.POSIXct("2019-12-01", tz = "UTC")); t1 <- as.numeric(as.POSIXct("2022-11-01", tz = "UTC"))

read_sizes <- function(folder) {
  fs <- sort(Sys.glob(file.path(CEDA, folder, "20[12]?", "*.nc")))
  fs <- fs[!grepl("oldfiles", fs, ignore.case = TRUE)]
  rbindlist(lapply(fs, function(f) {
    d <- nc_open(f); on.exit(nc_close(d))
    t <- as.numeric(ncvar_get(d, "time"))
    if (max(t, na.rm = TRUE) < t0 || min(t, na.rm = TRUE) >= t1) return(NULL)
    A <- ncvar_get(d, "ambient_aerosol_size_distribution")            # ncdf4 returns the dimensions reversed
    D <- round(as.numeric(ncvar_get(d, "ambient_aerosol_particle_diameter")), 4)
    if (nrow(A) != length(t)) A <- t(A)
    stopifnot(nrow(A) == length(t), ncol(A) == length(D))
    q <- as.integer(ncvar_get(d, "qc_flags")); q[is.na(q)] <- -1L
    ok <- rowSums(!is.finite(A) | A < 0) == 0
    x <- as.data.table(A); setnames(x, sprintf("d%.6g", D))
    x[, `:=`(t = t, q = q, ok = ok)]
    x
  }), use.names = TRUE, fill = TRUE)
}
# The largest SMPS diameter changes between months (572 to 661 nm) and the FIDAS starts at 0.154 um in October 2022. A bin outside the range of
# its month is left empty, not zero. The scripts that read these tables add up the measured range.
hourly <- function(x, sel) {
  y <- x[sel]; dc <- grep("^d[0-9]", names(y), value = TRUE)
  dc <- dc[order(as.numeric(sub("d", "", dc)))]
  y[, time := as.POSIXct(floor(t / 3600) * 3600, origin = "1970-01-01", tz = "UTC")]
  o <- y[, c(.(n = .N), lapply(.SD, mean)), by = time, .SDcols = dc]
  setorder(o, time); setcolorder(o, c("time", "n", dc)); o
}
wr <- function(o, name) { f <- file.path(OUT, name); fwrite(o, sub("\\.gz$", "", f), dateTimeAs = "write.csv"); system2("gzip", c("-f", sub("\\.gz$", "", f))) }

s <- read_sizes("OSCA_MAQS_SMPS-CPC_aerosol"); s <- s[!duplicated(t)]
wr(hourly(s, s$q == 1 & s$ok), "smps_hourly.csv.gz"); rm(s); invisible(gc())
f <- read_sizes("OSCA_Manc_FIDAS_Distribution"); f <- f[!duplicated(t)]
wr(hourly(f, f$q == 1 & f$ok), "fidas_hourly.csv.gz")       # flag 1 only: the main analysis
wr(hourly(f, f$ok), "fidasall_hourly.csv.gz")               # every flag: the flag sensitivity test
cat("FIDAS minutes by flag:\n"); print(f[, .N, by = q][order(q)])
