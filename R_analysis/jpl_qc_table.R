# JPL column of the manuscript's data availability and quality-control table: counts only, no new analysis.
# Run in the Plantower_size folder:  Rscript R_analysis/jpl_qc_table.R
invisible(capture.output(suppressMessages(source("R_analysis/jpl_bias_analysis.R"))))
rows <- list(); add <- function(section, item, value) rows[[length(rows) + 1]] <<- data.table(section, item, value = as.character(value))
pct <- function(a, b) sprintf("%d (%.1f%%)", a, 100 * a / b)
day_txt <- function(h) format(hour_date(h), "%d %b %Y")
span <- function(h) paste(day_txt(min(h)), "to", day_txt(max(h)))
q3 <- function(x, d = 2) sprintf(paste0("%.", d, "f (IQR %.", d, "f to %.", d, "f)"), median(x), quantile(x, .25), quantile(x, .75))

raw <- fread(data_file("PurpleAir PA-II_2-min.csv")); setnames(raw, 1, "time")
raw[, sec := to_seconds(time, "%m/%d/%Y %I:%M:%S %p")]
S <- "PurpleAir"
add(S, "Units in the file", uniqueN(raw$sensor_index)); add(S, "Sensor index", paste(unique(raw$sensor_index), collapse = ", "))
add(S, "Two-minute records", nrow(raw)); add(S, "Records with unreadable time", sum(is.na(raw$sec)))
add(S, "Records with a repeated time", sum(duplicated(raw[!is.na(sec), sec])))
add(S, "Records missing a channel (A or B)", pa[, sum(is.na(pm2.5_cf_1_a) | is.na(pm2.5_cf_1_b))])
add(S, "Monitoring period", span(pa_h$hour))
nh <- nrow(pa_h); few <- pa_h$readings < MIN_READINGS
dis <- pa_h[, abs(A - B) > MAX_AB_DIFF & abs(A - B) / ((A + B) / 2) > MAX_AB_REL]; dis[is.na(dis)] <- FALSE
add(S, "Hours with any reading", nh); add(S, "Hours in the period with no reading", diff(range(pa_h$hour)) + 1 - nh)
add(S, "Hours removed, fewer than 23 of 30 readings", pct(sum(few), nh))
add(S, "Hours then removed, channel disagreement", pct(sum(dis & !few), nh))
add(S, "Valid hours", pct(sum(pa_h$ok), nh)); stopifnot(sum(pa_h$ok) == nh - sum(few) - sum(dis & !few))
g <- pa_h[readings >= MIN_READINGS & is.finite(A) & is.finite(B)]
add(S, "Channel A against B, hourly Pearson r, before the disagreement test", round(cor(g$A, g$B), 3))
add(S, "Absolute A minus B, ug/m3, hourly median", q3(abs(g$A - g$B)))
add(S, "A minus B, ug/m3, hourly median", round(median(g$A - g$B), 2))

S <- "GRIMM"
gv <- gr[is.finite(hour)]; add(S, "Hourly records", nrow(gr)); add(S, "Records with a repeated hour", sum(duplicated(gv$hour)))
add(S, "Hours with valid PM2.5", sum(is.finite(gv$g_pm25))); add(S, "Period of valid PM2.5", span(gv[is.finite(g_pm25), hour]))
add(S, "Hours with valid size counts, 0.25 to 2.5 um", sum(is.finite(rowSums(counts[, fine])))); add(S, "Hours with PM2.5 but no size counts", sum(is.finite(gr$g_pm25) & !is.finite(rowSums(counts[, fine]))))
add(S, "Hours with valid PurpleAir and GRIMM", nrow(both)); add(S, "Period of shared hours", span(both$hour))
add(S, "Shared hours removed from hourly tests, GRIMM below 1 ug/m3", pct(nrow(both) - nrow(hourly), nrow(both)))
add(S, "Hours in hourly analysis", nrow(hourly))
byday <- both[, .(hours = .N), by = .(day = day_id(hour))]
add(S, "Days with any shared hour", nrow(byday)); add(S, "Days removed, fewer than 18 shared hours", pct(sum(byday$hours < MIN_HOURS_DAY), nrow(byday)))
add(S, "Days in daily GRIMM analysis", nrow(daily)); add(S, "Daily GRIMM days below 1 ug/m3 (kept)", sum(daily$ref < 1))

S <- "Filters"
fl <- sp[, .(id = trimws(Filter_ID), start = hour_id(to_seconds(sprintf("%d-%d-%d %d", as.integer(Start_Year_local), as.integer(Start_Month_local),
  as.integer(Start_Day_local), as.integer(Start_hour_local)), "%Y-%m-%d %H")), ref = as.numeric(Value))]
fl[, `:=`(pa_h = vapply(start, function(s) sum(all_h$ok[all_h$hour >= s & all_h$hour < s + 24]), 0L), gr_h = vapply(start, function(s) sum(!is.na(all_h$g_pm25[all_h$hour >= s & all_h$hour < s + 24])), 0L))]
add(S, "PM2.5 mass filters", nrow(fl)); add(S, "Filters with missing mass", sum(!is.finite(fl$ref))); add(S, "First and last start", span(fl$start))
p1 <- fl$pa_h >= MIN_HOURS_DAY; g1 <- fl$gr_h >= MIN_HOURS_DAY; m1 <- is.finite(fl$ref)
add(S, "With 18 or more valid PurpleAir hours", sum(p1 & m1)); add(S, "With 18 or more GRIMM hours", sum(g1 & m1))
add(S, "Removed, too few PurpleAir hours only", sum(!p1 & g1 & m1)); add(S, "Removed, too few GRIMM hours only", sum(p1 & !g1 & m1)); add(S, "Removed, too few of both", sum(!p1 & !g1 & m1))
add(S, "Filter days in size analysis", nrow(filters)); add(S, "Period of filter days in size analysis", span(filters$start)); add(S, "Those below 1 ug/m3", sum(filters$ref < 1))
stopifnot(sum(p1 & g1 & m1) == nrow(filters))

S <- "Filter composition"
ch <- fread(data_file("FilterBased_ChemSpecPM25_SPARTAN.csv"), skip = 1, fill = TRUE); setnames(ch, trimws(names(ch)))
ch[, `:=`(par = trimws(iconv(Parameter_Name, "", "ASCII", sub = "")), v = suppressWarnings(as.numeric(Value)), id = trimws(Filter_ID))]
for (k in c("Sulfate PM2.5", "Nitrate PM2.5", "Ammonium PM2.5", "BC PM2.5", "Silicon PM2.5", "Calcium PM2.5")) {
  d <- ch[par == k & is.finite(v)]; used <- fl[p1 & g1 & m1 & id %in% d$id]
  add(S, paste0(sub(" PM2.5", "", k), ": filters measured; of these in size analysis"), sprintf("%d; %d (starts %s)", uniqueN(d$id), nrow(used), span(fl[id %in% d$id, start]))) }

S <- "SEMS"
for (p in list(list(sems_fall, "ADI SEMS_1-min_2023.csv", "%Y/%m/%d %I:%M:%S %p", "fall 2022", NULL), list(sems_spring, "ADI SEMS_1-min_2022.csv", "%m/%d/%Y %I:%M:%S %p", "May 2023", "Pulse height (mV)"))) {
  x <- fread(data_file(p[[2]]), fill = TRUE); tc <- names(x)[startsWith(names(x), "Time (PST")][1]; x[, hour := hour_id(to_seconds(x[[tc]], p[[3]]))]
  add(S, paste("Scans,", p[[4]]), nrow(x)); add(S, paste("Period,", p[[4]]), span(x[!is.na(hour), hour])); add(S, paste("Hours with any scan,", p[[4]]), uniqueN(x[!is.na(hour), hour]))
  h <- p[[1]]$hour; add(S, paste("Hours with 20 or more scans,", p[[4]]), length(h)); hg <- intersect(h, gr[is.finite(g_pm25), hour]); add(S, paste("Of these with GRIMM,", p[[4]]), length(hg))
  low <- integer(0); if (!is.null(p[[5]])) { z <- x[!is.na(hour), .(ph = as.numeric(median(as.numeric(get(p[[5]])), na.rm = TRUE))), by = hour]; low <- z[ph < 300, hour] }
  hu <- setdiff(hg, low); add(S, paste("Removed, optical pulse below 300 mV,", p[[4]]), if (is.null(p[[5]])) "not recorded in this file" else length(hg) - length(hu))
  add(S, paste("Hours used; days,", p[[4]]), paste0(length(hu), "; ", uniqueN(day_id(hu)))); add(S, paste("Of these with valid PurpleAir,", p[[4]]), sum(hu %in% both$hour)) }
rows <- rbindlist(rows); fwrite(rows, file.path(out_dir, "jpl_qc_table.csv")); print(rows, nrows = 200)
