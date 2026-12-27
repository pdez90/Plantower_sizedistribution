# Daily composition (ACSM, AE33 black carbon, XACT elements) from the CEDA NetCDF files.
suppressMessages({library(data.table); library(ncdf4)})
a <- commandArgs(trailingOnly = TRUE)
if (!exists("CEDA")) CEDA <- a[1]
if (!exists("OUT")) OUT <- if (length(a) >= 2) a[2] else "."
if (!exists("BC_MIN_MINUTES")) BC_MIN_MINUTES <- 45
if (!exists("BC_CHANNEL")) BC_CHANNEL <- "BC880"
sp <- c("Org", "SO4", "NO3", "NH4", "Chl")

canon <- function(n) {
  s <- tolower(n)
  for (k in list(c("nitrate", "NO3"), c("sulfate", "SO4"), c("sulphate", "SO4"), c("ammoni", "NH4"), c("organic", "Org"), c("chlorid", "Chl")))
    if (grepl(k[1], s, fixed = TRUE)) return(k[2])
  if (grepl("uvpm", s)) return("UVPM")
  m <- regmatches(s, regexec("black_carbon(_([0-9]{3}))?", s))[[1]]
  if (length(m)) return(paste0("BC", if (nzchar(m[3])) m[3] else "880"))
  m <- regmatches(s, regexec("^mass_conc_of_([a-z]{1,2})_(pm[0-9]+\\.?[0-9]*)", s))[[1]]
  if (length(m)) { e <- paste0(toupper(substr(m[2], 1, 1)), substr(m[2], 2, 2)); fr <- toupper(m[3]); if (fr == "PM2") fr <- "PM2.5"; return(paste0(e, "_", fr)) }
  n
}

ver <- function(f) { m <- regmatches(f, regexec("_v([0-9]+(\\.[0-9]+)*)\\.nc$", f))[[1]]
  if (!length(m)) return(0); p <- as.numeric(strsplit(m[2], ".", fixed = TRUE)[[1]]); sum(p * 100^-(seq_along(p) - 1)) }
readinst <- function(inst) {
  fs <- sort(Sys.glob(file.path(CEDA, inst, "20*", "*.nc"))); fs <- fs[!grepl("oldfiles", fs, ignore.case = TRUE)]
  rbindlist(lapply(fs, function(f) {
    d <- nc_open(f); on.exit(nc_close(d)); t <- as.numeric(ncvar_get(d, "time")); x <- data.table(time = t)
    for (n in names(d$var)) if (startsWith(tolower(n), "mass_conc")) {
      v <- as.numeric(ncvar_get(d, n)); if (length(v) != length(t)) next
      qn <- names(d$var)[tolower(names(d$var)) == paste0("qc_flag_", tolower(n))]
      q <- if (length(qn)) as.numeric(ncvar_get(d, qn[1])) else rep(NA_real_, length(t))
      cn <- canon(n); x[, (cn) := v]; x[, (paste0("q_", cn)) := q]
    }
    x[, `:=`(file = basename(f), ver = ver(basename(f)))]; x
  }), use.names = TRUE, fill = TRUE)
}
hr <- function(t) as.POSIXct(floor(t / 3600) * 3600, origin = "1970-01-01", tz = "UTC")

# ACSM: one record per time stamp, from the newest file version
a0 <- readinst("OSCA_MAQS_ACSM_non-refractory"); setorder(a0, time, ver); a0 <- a0[!duplicated(time, fromLast = TRUE)]
Q <- as.matrix(a0[, paste0("q_", sp), with = FALSE]) == 2; Q[is.na(Q)] <- FALSE; allb <- rowSums(Q) == length(sp)
cat("ACSM records:", nrow(a0), " all five species flagged:", round(mean(allb), 3), "\n")

# AE33 black carbon, hourly from good minutes
b <- readinst("OSCA_MAQS_AE33_BC_UVPM")
stopifnot(BC_CHANNEL %in% names(b))
b <- b[get(paste0("q_", BC_CHANNEL)) == 1 & !is.na(get(BC_CHANNEL)), .(time, BC = get(BC_CHANNEL))]; b <- b[!duplicated(time)]
bh <- b[, .(BC = mean(BC), nb = .N), by = .(hour = hr(time))][nb >= BC_MIN_MINUTES, .(hour, BC)]

# XACT elements: daily mean of good records, at least 9 a day
x <- readinst("OSCA_MAQS_XACT_elemental_comp"); x[, date := as.IDate(hr(time))]
xc <- as.vector(outer(c("Si", "Ca", "Ti", "Fe", "K", "S", "Cl"), c("PM2.5", "PM10"), paste, sep = "_"))
xd <- Reduce(function(p, q) merge(p, q, by = "date", all = TRUE), lapply(xc, function(cn) {
  g <- x[get(paste0("q_", cn)) == 1 & !is.na(get(cn)), .(m = mean(get(cn)), n = .N), by = date]; g <- g[n >= 9, .(date, m)]; setnames(g, "m", cn); g }))

build <- function(strict) {
  a1 <- copy(a0)
  if (strict) { for (s in sp) a1[get(paste0("q_", s)) != 1 | is.na(get(paste0("q_", s))), (s) := NA_real_] } else a1[allb, (sp) := NA_real_]
  ah <- a1[, lapply(.SD, mean, na.rm = TRUE), by = .(hour = hr(time)), .SDcols = sp]
  for (s in sp) set(ah, which(is.nan(ah[[s]])), s, NA_real_)
  ah <- ah[!is.na(Org) & !is.na(SO4) & !is.na(NO3) & !is.na(NH4)]
  hh <- merge(ah, bh, by = "hour", all = TRUE); hh[, date := as.IDate(hour)]
  d <- hh[, c(lapply(.SD, mean, na.rm = TRUE), .(n_acsm_h = sum(!is.na(Org)), n_bc_h = sum(!is.na(BC)))), by = date, .SDcols = c(sp, "BC")]
  for (s in c(sp, "BC")) set(d, which(is.nan(d[[s]])), s, NA_real_)
  d[n_acsm_h < 18, (sp) := NA_real_]; d[n_bc_h < 18, BC := NA_real_]
  d <- merge(d, xd, by = "date", all = TRUE); setorder(d, date)
  setcolorder(d, c("date", sp, "BC", "n_acsm_h", "n_bc_h"))
  for (v in setdiff(names(d), c("date", "n_acsm_h", "n_bc_h"))) set(d, j = v, value = round(d[[v]], 5))
  d
}
fwrite(build(FALSE), file.path(OUT, "manchester_composition_daily.csv"))
fwrite(build(TRUE), file.path(OUT, "manchester_composition_daily_goodonly.csv"))
