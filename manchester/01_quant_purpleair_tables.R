# QUANT (Zenodo 10775692) PurpleAir and reference tables for Manchester, London and York.
# Usage: Rscript 01_quant_purpleair_tables.R <folder with ref.csv and sens.csv> <output folder>
# Writes: quant_purpleair_unit_qc.csv, manchester_usable_hours.csv, hourly_air.csv, hourly_purpleair_by_monitor.csv
suppressMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
if (!exists("ZEN")) ZEN <- if (length(a) >= 1) a[1] else "zen/quant"
if (!exists("OUT")) OUT <- if (length(a) >= 2) a[2] else "."
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
utc <- function(x) if (inherits(x, "POSIXct")) x else as.POSIXct(x, tz = "UTC", tryFormats = c("%Y-%m-%d %H:%M:%S", "%Y-%m-%d"))

ref <- fread(file.path(ZEN, "ref.csv")); ref[, time := utc(time)]; stopifnot(!anyNA(ref$time))
sens <- fread(file.path(ZEN, "sens.csv"), colClasses = list(character = c("flag", "flagreason")))
pa <- sens[grepl("^(pa|purple)", instrument, ignore.case = TRUE) & measurand == "PM2.5"]; rm(sens); invisible(gc())
pa[, time := utc(time)]; stopifnot(!anyNA(pa$time))
pa <- pa[is.na(flag) | flag != "Error"]

# One row per monitor and hour; columns atm1, atm2, ind1, ind2 (label and channel). Duplicates are averaged.
pa[, col := paste0(substr(version, 1, 3), sensornumber)]
w <- dcast(pa, location + instrument + time ~ col, value.var = "measurement", fun.aggregate = mean)
for (v in c("atm1", "atm2", "ind1", "ind2")) if (!v %in% names(w)) w[, (v) := NA_real_]
# CF=1 is the higher of the two labels (the labels are swapped for some units and dates); both must be present.
w[, c1 := ifelse(is.na(atm1) | is.na(ind1), NA, pmax(atm1, ind1))]
w[, c2 := ifelse(is.na(atm2) | is.na(ind2), NA, pmax(atm2, ind2))]
w[, `:=`(dif = abs(c1 - c2), p = (c1 + c2) / 2)]
w[, both := !is.na(c1) & !is.na(c2)]
w[, fail := both & dif > 5 & dif > .61 * p]
w[, ok := both & !fail & p < 1000]

R <- ref[measurand == "PM2.5", .(time, location, ref = measurement)]
rh <- ref[measurand == "RelHumidity", .(time, location, rh = measurement)]
cat("duplicate reference hours:", sum(duplicated(R[, .(time, location)])), " duplicate humidity hours:", sum(duplicated(rh[, .(time, location)])), "\n")
stopifnot(!anyDuplicated(R[, .(time, location)]), !anyDuplicated(rh[, .(time, location)]))
v <- merge(merge(w, R, by = c("time", "location"), all.x = TRUE), rh, by = c("time", "location"), all.x = TRUE)
v[, okr := ok & !is.na(ref)]

# 1. Channel agreement and usable days by monitor
s <- v[, .(both = sum(both), fail = sum(fail), ok = sum(ok), ok_ref = sum(okr)), by = .(location, instrument)]
s[, failpct := round(100 * fail / both, 2)]
d18 <- v[okr == TRUE, .N, by = .(location, instrument, day = as.IDate(time))][, .(days18 = sum(N >= 18)), by = .(location, instrument)]
s <- merge(s, d18, by = c("location", "instrument"), all.x = TRUE); s[is.na(days18), days18 := 0L]
setcolorder(s, c("location", "instrument", "both", "fail", "ok", "failpct", "ok_ref", "days18")); setorder(s, location, instrument)
fwrite(s, file.path(OUT, "quant_purpleair_unit_qc.csv"))

# 2. Manchester usable hours (median across valid monitors)
mm <- v[location == "Manchester" & okr == TRUE]
ok <- mm[, .(units = uniqueN(instrument), purpleair_cf1 = median(p), ref_pm25 = ref[1], rh = rh[1]), by = time]; setorder(ok, time)
ok[, day_has_18h := .N >= 18, by = as.IDate(time)]
uh <- copy(ok); for (x in c("purpleair_cf1", "ref_pm25", "rh")) uh[, (x) := round(get(x), 3)]
fwrite(uh, file.path(OUT, "manchester_usable_hours.csv"), dateTimeAs = "write.csv")

# 3. Hourly PurpleAir by monitor, and the hourly table used by the report
wm <- w[location == "Manchester" & ok == TRUE]
W <- dcast(wm, time ~ instrument, value.var = "p"); setorder(W, time)
ins <- setdiff(names(W), "time")
fwrite(W, file.path(OUT, "hourly_purpleair_by_monitor.csv"), dateTimeAs = "write.csv")
med <- function(M) apply(M, 1, function(z) if (all(is.na(z))) NA_real_ else median(z, na.rm = TRUE))
H <- data.table(time = W$time, pa_med = med(as.matrix(W[, ..ins])), pa_1_6 = med(as.matrix(W[, .(PA1, PA6)])), PA1 = W$PA1, PA6 = W$PA6)
m <- ref[location == "Manchester" & measurand %in% c("Temperature", "Temp", "RelHumidity", "PM2.5")]
Tm <- dcast(m, time ~ measurand, value.var = "measurement", fun.aggregate = mean)
H <- merge(H, Tm, by = "time", all = TRUE); setorder(H, time)
fwrite(H, file.path(OUT, "hourly_air.csv"), dateTimeAs = "write.csv")
cat("monitors:", nrow(s), " Manchester usable hours:", nrow(ok), " days with 18 h:", uniqueN(as.IDate(ok[day_has_18h == TRUE]$time)),
    " hourly_air rows:", nrow(H), "\n")
