# Step 6 (ADDED). Model 1 on the 518 ASCENT station-days of the paper, with outdoor weather and with the corrected humidity and temperature inside the PurpleAir housing.
# Rscript 6_ascent_518_days.R <ascent_size_bins_518_days.csv.gz> <sites.rds> <results folder>
a0 <- commandArgs(FALSE); HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", a0, value = TRUE)))); source(file.path(HERE, "functions.R")); a <- commandArgs(TRUE)
X <- fread(cmd = paste("gzip -dc", shQuote(a[1]))); KAP <- sapply(readRDS(a[2])$S, `[[`, "kappa"); bins <- grep("^dN_", names(X), value = TRUE); D <- as.numeric(sub("dN_", "", bins))
NM <- c(Rubidoux = "Rubidoux", LookRock = "Look Rock", SouthDeKalb = "South DeKalb"); stopifnot(all(X$site %in% names(NM)))
site <- function(s0, weather) { x <- X[site == s0]
  h <- if (weather == "outdoor") x[, .(time = hour_start_utc, day = as.IDate(day), pa = pa_cf1_ug_m3, rh = outdoor_rh, temp = outdoor_temp_c, otemp = outdoor_temp_c, vraw = outdoor_rh*es(outdoor_temp_c))] else
    x[, .(time = hour_start_utc, day = as.IDate(day), pa = pa_cf1_ug_m3, rh = housing_rh, temp = housing_temp_c, otemp = housing_temp_c-2.7, vraw = housing_rh*es(housing_temp_c))]   # housing 2.7 C above outdoor air
  M <- as.matrix(x[, ..bins]); ok <- complete.cases(h) & rowSums(is.na(M)) == 0; list(h = h[ok], X = M[ok, , drop = FALSE], D = D, kappa = KAP[[NM[[s0]]]]) }
q <- CJ(site = names(NM), weather = c("outdoor", "housing, corrected"), growth = c(TRUE, FALSE), sorted = FALSE)
R <- mclapply(seq_len(nrow(q)), function(i) { s <- site(q$site[i], q$weather[i]); d <- days(s); H <- hourly(s, 1, .01, if (q$growth[i]) list(k = s$kappa, dT = 4.8) else NULL); y <- log(d$pa); E <- lomo(base(d), daily(s, d, H), y, d$mon)
  B <- boot(E, d$wk); v <- rms(E); b <- band(v[-(1:2)], B[, -(1:2)]); r <- r2(E, y); x <- v-v["B"]; at <- function(z) { j <- sprintf("%.3f", z); k <- B[, j]-B[, "B"]; c(x[[j]], quantile(k, c(.025, .975), names = FALSE)) }; m <- at(.25)
  data.table(site = NM[[q$site[i]]], weather = q$weather[i], growth = q$growth[i], given_days = uniqueN(X[site == q$site[i], day]), days = nrow(d), best = GRID[b["best"]], lowest = GRID[b["first"]], highest = GRID[b["last"]], R2_figure5 = r["A"], R2_none = r["B"], R2_best = max(r[-(1:2)]), RMSE_0.25_minus_none = m[1], lo = m[2], hi = m[3]) }, mc.cores = 4)
bad <- vapply(R, inherits, TRUE, "try-error"); if (any(bad)) stop(R[[which(bad)[1]]])
R <- rbindlist(R); fwrite(R[, lapply(.SD, function(v) if (is.double(v)) signif(v, 5) else v)], file.path(a[3], "ascent_518_days.csv")); options(width = 200); print(R[, lapply(.SD, function(v) if (is.double(v)) round(v, 3) else v)])
