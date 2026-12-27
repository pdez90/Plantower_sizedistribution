# jpl_shared.R   Shared by jpl_bias_analysis.R, misclassification_test.R and figure5_check/4_ambient_check.R: JPL data, size measures, daily and filter averages.
# Set data_dir (JPL data folder) before sourcing.
suppressPackageStartupMessages(library(data.table))
invisible(Sys.setlocale("LC_TIME", "C"))  # so that AM/PM is read correctly
set.seed(1)
data_file <- function(name) file.path(data_dir, name)

# ---- Settings ---------------------------------------------------------------------------

MIN_READINGS   <- 23    # of 30 two-minute PurpleAir readings in an hour (75%)
MAX_AB_DIFF    <- 5     # ug/m3; an hour is dropped only if both A/B limits are exceeded
MAX_AB_REL     <- 0.61
MIN_HOURS_DAY  <- 18
MIN_GRIMM_PM   <- 1     # ug/m3, hourly ratios only
MIN_SEMS_SCANS <- 20    # per hour
N_BOOT         <- 1000  # resamples of whole weeks
LAMBDA         <- 0.657 # PMS5003 laser wavelength, um (Ouimette et al. 2024)
REF_INDEX      <- complex(real = 1.52, imaginary = 0.002)

# ---- Helpers ----------------------------------------------------------------------------

to_seconds <- function(x, fmt) as.numeric(as.POSIXct(x, format = fmt, tz = "Etc/GMT+8"))
hour_id    <- function(sec) floor(sec / 3600)               # hours since 1970, UTC
day_id     <- function(hour) floor((hour - 8) / 24)         # PST calendar day
week_id    <- function(hour) floor((day_id(hour) + 3) / 7)  # Monday to Sunday
hour_date  <- function(hour) as.POSIXct(hour * 3600, origin = "1970-01-01", tz = "Etc/GMT+8")

r2 <- function(data, y, xs) {
  d <- as.data.frame(data)[, c(y, xs)]
  d <- d[complete.cases(d), ]
  summary(lm(reformulate(xs, y), data = d))$r.squared
}

# R2 of a straight-line fit, with a 95% interval from resampling whole weeks
r2_ci <- function(data, y, x, B = N_BOOT) {
  d <- data.table(x = data[[x]], y = data[[y]], w = data$week)[is.finite(x) & is.finite(y)]
  s <- as.matrix(d[, .(n = .N, sx = sum(x), sy = sum(y), sxx = sum(x^2),
                       syy = sum(y^2), sxy = sum(x * y)), by = w][, -1])
  from_sums <- function(m) {
    (m[6] - m[2] * m[3] / m[1])^2 / ((m[4] - m[2]^2 / m[1]) * (m[5] - m[3]^2 / m[1]))
  }
  boot <- replicate(B, from_sums(colSums(s[sample(nrow(s), replace = TRUE), , drop = FALSE])))
  q <- quantile(boot, c(.025, .975), names = FALSE)
  data.table(n = nrow(d), R2 = from_sums(colSums(s)), lo = q[1], hi = q[2],
             slope_sign = sign(cor(d$x, d$y)))
}

# Sauter mean diameter: sum(n d^3) / sum(n d^2)
sauter <- function(n, d) as.vector(n %*% d^3) / as.vector(n %*% d^2)

# ---- PurpleAir --------------------------------------------------------------------------

message("Reading PurpleAir")
pa <- fread(data_file("PurpleAir PA-II_2-min.csv"))
setnames(pa, 1, "time")
pa[, sec := to_seconds(time, "%m/%d/%Y %I:%M:%S %p")]
pa <- unique(pa[!is.na(sec)], by = "sec")
pa[, pm := (pm2.5_cf_1_a + pm2.5_cf_1_b) / 2]
pa_h <- pa[, .(pa = mean(pm, na.rm = TRUE),
               A = mean(pm2.5_cf_1_a, na.rm = TRUE),
               B = mean(pm2.5_cf_1_b, na.rm = TRUE),
               pa_rh = mean(humidity, na.rm = TRUE),
               readings = sum(!is.na(pm))), by = .(hour = hour_id(sec))]
pa_h[, ok := readings >= MIN_READINGS &
       !(abs(A - B) > MAX_AB_DIFF & abs(A - B) / ((A + B) / 2) > MAX_AB_REL)]
pa_h[is.na(ok), ok := FALSE]

# ---- GRIMM ------------------------------------------------------------------------------

message("Reading GRIMM")
gr <- fread(data_file("GRIMM EDM164_1-hr_Nov2021-May2023.csv"))
setnames(gr, 1:4, c("time", "g_pm10", "g_pm25", "g_pm1"))
gr[, hour := hour_id(to_seconds(time, "%m/%d/%Y %I:%M %p"))]
bin_names <- names(gr)[startsWith(names(gr), "(")]
bin_lo <- as.numeric(sub("^\\(([0-9.]+)-([0-9.]+).*$", "\\1", bin_names, useBytes = TRUE))
bin_hi <- as.numeric(sub("^\\(([0-9.]+)-([0-9.]+).*$", "\\2", bin_names, useBytes = TRUE))
bin_mid <- sqrt(bin_lo * bin_hi)
counts <- as.matrix(gr[, ..bin_names])  # particles per litre
acc  <- bin_hi <= 1.0001                # 0.25 to 1 um
fine <- bin_hi <= 2.5001                # 0.25 to 2.5 um
gr[, smd := 1000 * sauter(counts[, acc], bin_mid[acc])]
gr[, share_gt1 := 1 - g_pm1 / g_pm25]

# ---- Response predicted by the model of Ouimette et al. (2024), Eq. 13 to 16 ------------

# Mie scattering efficiency of a homogeneous sphere (Bohren and Huffman recurrences)
q_sca <- function(x, m) {
  n_max <- as.integer(x + 4 * x^(1/3) + 2)
  mx <- m * x
  n_down <- as.integer(max(n_max, Mod(mx)) + 16)
  D <- complex(n_down + 1)                      # D[n + 1] is the log derivative at order n
  for (n in n_down:1) D[n] <- n / mx - 1 / (D[n + 1] + n / mx)
  p0 <- cos(x); p1 <- sin(x); c0 <- -sin(x); c1 <- cos(x)
  s <- 0
  for (n in seq_len(n_max)) {
    p  <- (2 * n - 1) * p1 / x - p0
    cc <- (2 * n - 1) * c1 / x - c0
    xi  <- complex(real = p,  imaginary = -cc)
    xi1 <- complex(real = p1, imaginary = -c1)
    ta <- D[n + 1] / m + n / x
    tb <- D[n + 1] * m + n / x
    a <- (ta * p - p1) / (ta * xi - xi1)
    b <- (tb * p - p1) / (tb * xi - xi1)
    s <- s + (2 * n + 1) * (Mod(a)^2 + Mod(b)^2)
    p0 <- p1; p1 <- p; c0 <- c1; c1 <- cc
  }
  2 * s / x^2
}
stopifnot(abs(q_sca(10, 1.5 + 0i) - 2.882) < 0.001)  # published test value

# Fraction of particles sized correctly (Eq. 16; the log is base 10, which matches Table 1)
sizing_eff <- function(d) pmin(1, exp(-3.22 * log10(d / 0.30)))
# Optional lower detection limit: 50% counted at 0.30 um and 1% at 0.20 um (their Fig. 7)
detect_eff <- function(d) 1 / (1 + (d / 0.30)^(-log(99) / log(1.5)))

# Average a function of diameter across each size bin, assuming an even spread in log(d)
over_bin <- function(lo, hi, f, k = 12) {
  edges <- exp(seq(log(lo), log(hi), length.out = k + 1))
  mean(vapply(sqrt(edges[-1] * edges[-(k + 1)]), f, numeric(1)))
}
per_bin <- function(f) mapply(over_bin, bin_lo[fine], bin_hi[fine], MoreArgs = list(f = f))
scatter <- function(d) q_sca(pi * d / LAMBDA, REF_INDEX) * pi / 4 * d^2

w_vol  <- per_bin(function(d) pi / 6 * d^3)
w_pms  <- per_bin(function(d) scatter(d) * sizing_eff(d))
w_pmsd <- per_bin(function(d) scatter(d) * sizing_eff(d) * detect_eff(d))
cf <- counts[, fine]
gr[, pred       := as.vector(cf %*% w_pms)  / as.vector(cf %*% w_vol)]
gr[, pred_limit := as.vector(cf %*% w_pmsd) / as.vector(cf %*% w_vol)]

# Mass median diameter, 0.25 to 2.5 um, interpolated in log(d) within the median bin
vol <- sweep(cf, 2, w_vol, `*`)
cum <- t(apply(vol, 1, cumsum)) / rowSums(vol)
i   <- max.col(cum >= 0.5, ties.method = "first")
row <- seq_len(nrow(cum))
below <- ifelse(i > 1, cum[cbind(row, pmax(i - 1, 1))], 0)
frac  <- (0.5 - below) / (cum[cbind(row, i)] - below)
gr[, mmd := 1000 * bin_lo[fine][i] * (bin_hi[fine][i] / bin_lo[fine][i])^frac]

size_vars <- c("smd", "mmd", "share_gt1", "pred", "pred_limit")

# ---- Hourly data ------------------------------------------------------------------------

keep <- c("hour", "g_pm25", "g_pm1", size_vars)
all_h <- merge(pa_h, gr[, ..keep], by = "hour", all = TRUE)
all_h[is.na(ok), ok := FALSE]
both <- all_h[ok == TRUE & !is.na(g_pm25)]
hourly <- both[g_pm25 >= MIN_GRIMM_PM]
hourly[, `:=`(ratio = pa / g_pm25, diff = pa - g_pm25, ref = g_pm25, week = week_id(hour))]

# ---- Stitched Sauter diameter, 0.1 to 1 um: SEMS below the cut, GRIMM above ------------

read_sems <- function(name, fmt) {
  s <- fread(data_file(name), fill = TRUE)
  time_col <- names(s)[startsWith(names(s), "Time (PST")][1]
  size_cols <- grep("^[0-9]+(\\.[0-9]+)?$", names(s), value = TRUE)
  sec <- to_seconds(s[[time_col]], fmt)
  v <- s[, lapply(.SD, function(z) suppressWarnings(as.numeric(z))), .SDcols = size_cols]
  v[, hour := hour_id(sec)]
  v <- v[!is.na(hour)]
  med <- v[, lapply(.SD, median, na.rm = TRUE), by = hour, .SDcols = size_cols]
  n   <- v[, .(scans = sum(!is.na(.SD[[1]]))), by = hour, .SDcols = size_cols[21]]
  med <- merge(med, n, by = "hour")[scans >= MIN_SEMS_SCANS]
  d <- as.numeric(size_cols) / 1000                          # um
  dlog <- log10(d[2] / d[1])
  list(hour = med$hour, d = d, n = as.matrix(med[, ..size_cols]) * dlog * 1000)  # per litre
}

# cut in um; scale multiplies the GRIMM diameters, to test their alignment with SEMS
stitch <- function(sems, cut = 0.25, scale = 1, hours) {
  is <- match(hours, sems$hour); ig <- match(hours, gr$hour)
  k <- sems$d >= 0.1 & sems$d < cut
  num <- as.vector(sems$n[is, k, drop = FALSE] %*% sems$d[k]^3)
  den <- as.vector(sems$n[is, k, drop = FALSE] %*% sems$d[k]^2)
  for (j in seq_along(bin_lo)) {
    e <- exp(seq(log(bin_lo[j] * scale), log(bin_hi[j] * scale), length.out = 21))
    m <- sqrt(e[-1] * e[-21]); m <- m[m >= cut & m < 1]
    if (!length(m)) next
    num <- num + counts[ig, j] / 20 * sum(m^3)
    den <- den + counts[ig, j] / 20 * sum(m^2)
  }
  1000 * num / den
}

message("Reading SEMS")
sems_fall   <- read_sems("ADI SEMS_1-min_2023.csv", "%Y/%m/%d %I:%M:%S %p")  # Sep-Nov 2022
sems_spring <- read_sems("ADI SEMS_1-min_2022.csv", "%m/%d/%Y %I:%M:%S %p")  # May-Jun 2023
message("SEMS file named 2023 covers ",
        paste(format(hour_date(range(sems_fall$hour)), "%d %b %Y"), collapse = " to "))
message("SEMS file named 2022 covers ",
        paste(format(hour_date(range(sems_spring$hour)), "%d %b %Y"), collapse = " to "))

fall <- hourly[hour %in% sems_fall$hour]
fall[, smd_full := stitch(sems_fall, hours = hour)]
fall <- fall[is.finite(smd_full)]
spring <- hourly[hour %in% sems_spring$hour]
spring[, smd_full := stitch(sems_spring, hours = hour)]
spring <- spring[is.finite(smd_full)]

# SEMS / GRIMM counts where the two instruments overlap
overlap <- function(sems, hours, label) {
  is <- match(hours, sems$hour); ig <- match(hours, gr$hour)
  rbindlist(lapply(list(c(.25, .30), c(.30, .35), c(.35, .40), c(.25, .40)), function(r) {
    ks <- sems$d >= r[1] & sems$d < r[2]
    kg <- bin_lo >= r[1] - 1e-9 & bin_hi <= r[2] + 1e-9
    x <- rowSums(sems$n[is, ks, drop = FALSE]) / rowSums(counts[ig, kg, drop = FALSE])
    data.table(period = label, from_um = r[1], to_um = r[2], sems_over_grimm = median(x, na.rm = TRUE))
  }))
}
overlap_tab <- rbind(overlap(sems_fall, fall$hour, "fall 2022"),
                     overlap(sems_spring, spring$hour, "May 2023"))

sens <- CJ(cut = c(.25, .30, .35, .40), grimm_scale = c(.9, 1, 1.1, 1.2))
sens <- sens[.25 * grimm_scale <= cut + 1e-9]
sens <- sens[, {
  d <- copy(fall)
  d[, x := stitch(sems_fall, cut, grimm_scale, hour)]
  .(median_nm = median(d$x, na.rm = TRUE),
    r_with_pm25 = cor(d$x, d$g_pm25, use = "complete.obs"),
    R2_ratio = r2(d, "ratio", "x"),
    R2_added_after_rh_pm = r2(d, "ratio", c("pa_rh", "ref", "x")) - r2(d, "ratio", c("pa_rh", "ref")))
}, by = .(cut, grimm_scale)]

# ---- Daily data, GRIMM reference --------------------------------------------------------

daily <- both[, c(list(pa = mean(pa), ref = mean(g_pm25), pm1 = mean(g_pm1),
                       pa_rh = mean(pa_rh), hours = .N),
                  lapply(.SD, mean)),
              by = .(day = day_id(hour)), .SDcols = c("smd", "mmd", "pred", "pred_limit")]
daily <- daily[hours >= MIN_HOURS_DAY]
daily[, `:=`(share_gt1 = 1 - pm1 / ref, ratio = pa / ref, diff = pa - ref,
             week = floor((day + 3) / 7))]

# ---- SPARTAN filters, 9:00 to 9:00 PST --------------------------------------------------

sp <- fread(data_file("FilterBased_ChemSpecPM25_SPARTAN.csv"), skip = 1, fill = TRUE)
setnames(sp, trimws(names(sp)))
sp <- sp[grepl("PM2.5 mass", Parameter_Name, fixed = TRUE, useBytes = TRUE)]
filters <- sp[, .(start = hour_id(to_seconds(
  sprintf("%d-%d-%d %d", as.integer(Start_Year_local), as.integer(Start_Month_local),
          as.integer(Start_Day_local), as.integer(Start_hour_local)), "%Y-%m-%d %H")),
  ref = as.numeric(Value))]
filters <- filters[, {
  h <- all_h[hour >= start & hour < start + 24]
  p <- h[ok == TRUE]; g <- h[!is.na(g_pm25)]
  enough_g <- nrow(g) >= MIN_HOURS_DAY
  m <- function(v) if (enough_g) mean(g[[v]]) else NA_real_
  .(ref = ref, pa = if (nrow(p) >= MIN_HOURS_DAY) mean(p$pa) else NA_real_,
    pa_rh = mean(h$pa_rh, na.rm = TRUE), smd = m("smd"), mmd = m("mmd"),
    share_gt1 = if (enough_g) 1 - mean(g$g_pm1) / mean(g$g_pm25) else NA_real_,
    pred = m("pred"), pred_limit = m("pred_limit"))
}, by = start]
n_filters <- nrow(filters)
filters <- filters[complete.cases(filters)]
filters[, `:=`(ratio = pa / ref, diff = pa - ref, week = week_id(start))]

