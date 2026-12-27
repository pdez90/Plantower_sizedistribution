# Are the JPL SPARTAN filters one continuous day (9:00 to 9:00 PST), or 24 hours spread over more days?
# Part 1 reads the timestamps. Part 2 asks which interval PurpleAir and GRIMM agree with best.
# Part 3 repeats the main filter results without the filter whose end date is wrong, and without flagged ones.
# Run in the Plantower_size folder:  Rscript R_analysis/jpl_filter_interval_check.R

invisible(capture.output(suppressMessages(source("R_analysis/jpl_bias_analysis.R"))))
set.seed(5)

# ---- 1. Timestamps ----------------------------------------------------------------------

when <- function(p) hour_id(to_seconds(sprintf("%d-%d-%d %d", sp[[paste0(p, "_Year_local")]],
  sp[[paste0(p, "_Month_local")]], sp[[paste0(p, "_Day_local")]], sp[[paste0(p, "_hour_local")]]), "%Y-%m-%d %H"))
f <- sp[, .(id = trimws(Filter_ID), flag = trimws(Flag), sampled = Hours_sampled, mass = as.numeric(Value))]
f[, `:=`(start = when("Start"), end = when("End"))]
setorder(f, start)
f[, `:=`(elapsed = end - start, days_since_last = (start - shift(start)) / 24, used = start %in% filters$start)]
cat("\nMass filters:", nrow(f), "| used:", sum(f$used), "\n")
cat("Elapsed hours, all filters:\n"); print(table(f$elapsed)); cat("Elapsed hours, used filters:\n"); print(table(f[used == TRUE, elapsed]))
cat("Sampled hours:\n"); print(table(f$sampled)); cat("Days since the last filter:\n"); print(table(f$days_since_last))
cat("Filters where end minus start is not 24 h:\n")
print(f[elapsed != 24, .(id, start = format(hour_date(start)), end = format(hour_date(end)), sampled, mass, used)])
cat("Flags, used filters:\n"); print(table(f[used == TRUE, flag]))

# ---- 2. Which interval fits? ------------------------------------------------------------
# Mean of the hourly instruments from start + from to start + to hours, on one common set of filters

window_mean <- function(from, to, v) vapply(filters$start, function(s) {
  h <- all_h[hour >= s + from & hour < s + to]
  x <- if (v == "pa") h[ok == TRUE, pa] else h[!is.na(g_pm25), g_pm25]
  if (length(x) >= 0.75 * (to - from)) mean(x) else NA_real_
}, 0)
win <- rbind(data.table(interval = "one day", shift = seq(-72, 72, 6), len = 24),
             data.table(interval = c("three days from start", "nine days from start", "nine days centred", "nine days ending with filter"),
                        shift = c(0, 0, -96, -192), len = c(72, 216, 216, 216)))
for (v in c("pa", "grimm")) {
  M <- sapply(seq_len(nrow(win)), function(i) window_mean(win$shift[i], win$shift[i] + win$len[i], v))
  k <- complete.cases(M)
  win[, paste0("r_", v) := apply(M[k, ], 2, cor, y = filters$ref[k])]; win[, paste0("n_", v) := sum(k)]
  wk <- filters$week[k]; rows <- split(which(k), wk); a <- which(win$interval == "one day" & win$shift == 0)
  B <- replicate(2000, { i <- unlist(rows[sample(length(rows), replace = TRUE)], use.names = FALSE); cor(M[i, a], filters$ref[i]) - cor(M[i, ], filters$ref[i]) })
  q <- apply(B, 1, quantile, c(.025, .975), na.rm = TRUE)
  win[, paste0("lead_lo_", v) := q[1, ]]; win[, paste0("lead_hi_", v) := q[2, ]]   # r of the listed day minus r of this row
}
cat("\nCorrelation with filter mass, by interval (shift and len in hours; shift 0 is the listed day)\n")
print(win[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], nrows = 100)

# ---- 3. Do the filter results change? ---------------------------------------------------

filters <- merge(filters, f[, .(start, id, flag, elapsed)], by = "start")
groups <- list(`all used` = rep(TRUE, nrow(filters)), `without the wrong end date` = filters$elapsed == 24,
               `flagged SGP only or no flag` = filters$flag %in% c("", "SGP"))
res <- rbindlist(lapply(names(groups), function(g) rbindlist(lapply(c("ratio", "diff"), function(y)
  rbindlist(lapply(c("smd", "mmd", "share_gt1", "pred"), function(x)
    cbind(data.table(filters = g, bias = y, measure = x), r2_ci(filters[groups[[g]]], y, x))))))))
cat("\nR2 of bias on each size measure\n")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], nrows = 100)

fwrite(f[, .(id, start = format(hour_date(start)), end = format(hour_date(end)), elapsed, sampled, days_since_last, mass, flag, used)],
       "R_analysis/jpl_filter_intervals.csv")
fwrite(win, "R_analysis/jpl_filter_interval_fit.csv"); fwrite(res, "R_analysis/jpl_filter_interval_results.csv")
cat("\nWrote 3 CSV files to R_analysis\n")
