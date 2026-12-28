# Makes every table in data/ from the result files of the analyses.
# Run from the app folder after any analysis is rerun:
#   Rscript tools/make_data.R                     # result files of this repository (the folder above)
#   Rscript tools/make_data.R <folder> <folder>   # or other folders, searched in this order
# STATES=<Natural Earth GeoJSON of the US states> redraws the map outlines; without it they stay as they are. Only summaries are written:
# no daily or hourly values, and no names or numbers of individual monitors.
ROOTS <- commandArgs(TRUE); if (!length(ROOTS)) ROOTS <- ".."; GEO <- Sys.getenv("STATES")
stopifnot(file.exists("app.R"))
SRC <- list(                                                  # the path in the repository first, then other names of the same file
  ratio      = c("figures_us_uk/panel_b.csv", "manuscript/figure1_us_uk/panel_b.csv"),
  mix        = c("figures_us_uk/panel_c.csv", "manuscript/figure1_us_uk/panel_c.csv"),
  sizes      = c("figures_us_uk/panel_d.csv", "manuscript/figure1_us_uk/panel_d.csv"),
  sites      = c("figures_us_uk/locations.csv", "manuscript/figure1_us_uk/locations.csv"),
  uk_outline = c("figures_us_uk/uk_outline.csv", "manuscript/figure1_us_uk/uk_outline.csv"),
  local      = c("common_model/common_local.csv", "manuscript/common_model_evaluation/common_local.csv"),
  transfer   = c("common_model/common_transfer.csv", "manuscript/common_model_evaluation/common_transfer.csv"),
  pairs      = c("common_model/common_transfer_pairs.csv", "manuscript/common_model_evaluation/common_transfer_pairs.csv"),
  midpoint   = c("small_particle_response/results/pooled_midpoint.csv", "small-particle-response/results/pooled_midpoint.csv"),
  by_place   = c("small_particle_response/results/midpoint_ranges.csv", "small-particle-response/results/midpoint_ranges.csv"),
  recovery   = c("small_particle_response/results/recovery_test_all_places.csv", "small-particle-response/results/recovery_test_all_places.csv"),
  dry        = c("small_particle_response/results/dry_gain_by_category.csv", "small-particle-response/results/dry_gain_by_category.csv"),
  errors_all = c("small_particle_response/results/recovery_combined_errors.csv", "small-particle-response/results/recovery_combined_errors.csv"),
  errors_one = c("small_particle_response/results/recovery_combined_errors_by_site.csv", "small-particle-response/results/recovery_combined_errors_by_site.csv"),
  optics     = c("optical_response_to_calibration/results/local_results.csv", "optical-response-to-calibration/results/local_results.csv"),
  uk_models  = c("london/london_composition_models.csv", "european-sites/london/london_composition_models.csv"),
  uk_swap    = c("london/london_transfer.csv", "european-sites/london/london_transfer.csv"),
  us_to_uk   = c("london/ascent_to_uk.csv", "european-sites/london/ascent_to_uk.csv"),
  humidity   = c("london/humidity_quality.csv", "european-sites/london/humidity_quality.csv"),
  us_intervals = c("aim1_composition/output/nested_refitted_intervals.csv", "manuscript/humidity_correction/nested_refitted_intervals.csv"),
  us_models  = "aim1_composition/output/fu_C_paired_intervals.csv",
  man_all    = c("manchester/manchester_calibration_refitted.csv", "manuscript/restructured_draft_v5_3_1/source/manchester_calibration_refitted.csv"),
  us_sites   = "aim1_composition/output/transfer_scores.csv")
find_file <- function(k) { f <- as.vector(t(outer(ROOTS, SRC[[k]], file.path))); f <- f[file.exists(f)]; if (!length(f)) stop("No result file for ", k, ": ", paste(SRC[[k]], collapse = " or ")); f[1] }
src <- function(k) structure(read.csv(find_file(k), check.names = FALSE), class = c("result", "data.frame"))
`$.result` <- function(x, name) { if (!name %in% names(x)) stop("A result file no longer has the column ", name, call. = FALSE); x[[name]] }   # a renamed column must not become an empty one
out <- function(d, name) { num <- vapply(d, is.numeric, TRUE); d[num] <- lapply(d[num], signif, 10); write.csv(d, file.path("data", paste0(name, ".csv")), row.names = FALSE); invisible(d) }

NAMES <- c(Rubidoux = "Rubidoux", LookRock = "Look Rock", SouthDeKalb = "South DeKalb", QueensCollege = "Queens College", Lawrenceville = "Lawrenceville",
           LaCasa = "Denver La Casa", TableMountain = "Table Mountain", Manchester = "Manchester", London = "London")
PLACE <- c(Rubidoux = "Riverside area, California", LookRock = "Great Smoky Mountains, Tennessee", SouthDeKalb = "Atlanta area, Georgia", QueensCollege = "New York City, New York",
           Lawrenceville = "Pittsburgh, Pennsylvania", LaCasa = "Denver, Colorado", TableMountain = "near Boulder, Colorado", Manchester = "England", London = "Honor Oak Park, England")
USED <- c(Rubidoux = "sizes composition reference", LookRock = "sizes composition reference", SouthDeKalb = "sizes composition reference", QueensCollege = "composition reference", Lawrenceville = "composition reference",
          LaCasa = "sizes reference", TableMountain = "sizes", Manchester = "sizes composition reference", London = "sizes composition reference")

ROLE <- c(US3 = "This is one of the three US stations where we compared explaining and correcting the PurpleAir error. We also used its particle sizes to test the physical model.",
          US2 = "We used this station to test how well calibration equations work in new places. We did not use particle sizes from it.",
          LaCasa = "We used the particle sizes measured here to test the physical model. We did not use composition data from this station.",
          TableMountain = "We used published particle sizes from this station as an additional check of the physical model. There was no reference monitor.",
          UK = "We used this station to test the physical model, to compare explaining and correcting the PurpleAir error, and to test calibration equations from other places.")
role_of <- function(k) ROLE[ifelse(k %in% c("Rubidoux", "LookRock", "SouthDeKalb"), "US3", ifelse(k %in% c("QueensCollege", "Lawrenceville"), "US2", ifelse(k %in% names(ROLE), k, "UK")))]

## Where we measured
s <- src("sites"); s <- s[s$site %in% names(NAMES), ]
r <- src("ratio"); m <- src("mix"); i <- match(s$site, r$site); j <- match(s$site, m$site)
out(data.frame(site = NAMES[s$site], place = PLACE[s$site], country = s$country, lon = round(s$lon, 2), lat = round(s$lat, 2), used = USED[s$site], role = role_of(s$site), days = r$n[i], ratio_q05 = r$q05[i], ratio_q25 = r$q25[i],
  ratio_median = r$q50[i], ratio_q75 = r$q75[i], ratio_q95 = r$q95[i], share_of_days_reading_low = r$low[i], organics = m$Organics[j], sulfate = m$Sulfate[j], nitrate = m$Nitrate[j]), "sites")
z <- src("sizes"); out(data.frame(site = NAMES[z$site], diameter_um = z$d, volume_share = z$med, q25 = z$lo, q75 = z$hi, days = z$n), "typical_sizes")
uk <- src("uk_outline"); uk$country <- "UK"
if (nzchar(GEO)) {
  g <- jsonlite::fromJSON(GEO, simplifyVector = FALSE)$features; k <- 0; us <- list()
  for (f in g) { if (f$properties$iso_a2 != "US" || f$properties$postal %in% c("AK", "HI")) next
    co <- if (f$geometry$type == "Polygon") list(f$geometry$coordinates) else f$geometry$coordinates
    for (p in co) { k <- k + 1; x <- do.call(rbind, lapply(p[[1]], unlist)); us[[k]] <- data.frame(group = 1000 + k, lon = round(x[, 1], 3), lat = round(x[, 2], 3), country = "US") } }
  out(rbind(uk[, c("group", "lon", "lat", "country")], do.call(rbind, us)), "outlines") }

## Response of the sensor by particle diameter: Mie scattering (refractive index 1.52 + 0.002i, 0.657 um), the sizing efficiency of
## Ouimette et al. (2024, Table 1) and the additional attenuation of small particles, reconstructed from Figure 5 of that paper
qsca <- function(D, m = complex(real = 1.52, imaginary = .002), lam = .657) vapply(D, function(d) {
  x <- pi*d/lam; mx <- m*x; N <- as.integer(x+4*x^(1/3)+2); nd <- as.integer(max(N, Mod(mx))+16)
  L <- complex(nd+1); for (n in nd:1) L[n] <- n/mx-1/(L[n+1]+n/mx)
  p0 <- cos(x); p1 <- sin(x); c0 <- -sin(x); c1 <- cos(x); q <- 0
  for (n in 1:N) { p <- (2*n-1)*p1/x-p0; cc <- (2*n-1)*c1/x-c0; xi <- complex(real = p, imaginary = -cc); xi1 <- complex(real = p1, imaginary = -c1)
    ta <- L[n+1]/m+n/x; tb <- L[n+1]*m+n/x; a <- (ta*p-p1)/(ta*xi-xi1); b <- (tb*p-p1)/(tb*xi-xi1)
    q <- q+(2*n+1)*(Mod(a)^2+Mod(b)^2); p0 <- p1; p1 <- p; c0 <- c1; c1 <- cc }
  2*q/x^2 }, 0)
stopifnot(abs(qsca(10*.657/pi, complex(real = 1.5, imaginary = 0))-2.8820) < 1e-3)                                       # published value
S <- function(d) ifelse(d < .3, 1, exp(approx(log(c(.3,.4,.7,1,2,10)), log(c(1,.724,.34,.135,.047,.01)), log(d), rule = 2)$y))
P <- function(d) approx(c(.20,.22,.24,.25,.26,.28,.30), c(.01,.08,.30,.48,.70,.90,1), d, yleft = 0, yright = 1)$y
q <- src("midpoint"); MID <- q$best[q$version == "main" & q$model == 1 & q$growth][1]                                      # estimated midpoint, all locations together, with particle growth
D <- exp(seq(log(.05), log(5), length.out = 231)); per_volume <- 1.5*qsca(D)/D                                           # scattering cross-section / volume
out(data.frame(diameter_um = D, light_per_volume = per_volume, with_loss = per_volume*S(D)*P(D), without_loss = per_volume*S(D), estimated_loss = per_volume*S(D)*plogis((D-MID)/.01)), "response_curve")

## Testing the model at six sites. Every interval comes from resampled weeks with the models fitted again in each resample (columns "refit" of the result files)
SITE6 <- c("Manchester, to Aug 2020" = "Manchester, 2019-20", "Manchester, Sep 2020 to 23 Aug 2021" = "Manchester, 2020-21", "Manchester, from 24 Aug 2021" = "Manchester, 2021-22")
nm <- function(x) ifelse(x %in% names(SITE6), SITE6[x], x)
MOD <- c("Weather only" = "Weather only", "Total volume" = "Total particle volume", "Figure 5 model" = "Physical model", "No attenuation" = "Physical model without additional attenuation",
         "No attenuation, water at laser RH" = "Physical model with particle growth and no additional attenuation", "Figure 5 with water at laser RH" = "Physical model with particle growth")
l <- src("local"); l <- l[l$model %in% names(MOD), ]
out(data.frame(site = nm(l$site), days = l$days, months = l$months, predictor = MOD[l$model], explained = l$R2, error = l$RMSE, error_vs_amount = l$vs_volume, lo = l$vs_volume_refit_lo, hi = l$vs_volume_refit_hi, error_vs_model = l$vs_figure5, model_lo = l$vs_figure5_refit_lo, model_hi = l$vs_figure5_refit_hi), "model_local")
t6 <- src("transfer"); later <- names(SITE6)[2:3]
t6 <- t6[t6$model %in% names(MOD) & t6$train != "All other sites" & !t6$train %in% later & !t6$test %in% later & t6$train != t6$test, ]
t6$train <- nm(t6$train); t6$test <- nm(t6$test); t6$train[grepl("Manchester", t6$train)] <- "Manchester"; t6$test[grepl("Manchester", t6$test)] <- "Manchester"
out(data.frame(fitted_at = t6$train, used_at = t6$test, weather_terms = as.logical(t6$weather), predictor = MOD[t6$model], error_unchanged = t6$RMSE, error_offset_removed = t6$RMSE_shape,
  error_fitted_locally = t6$RMSE_local, vs_amount = t6$shape_vs_volume, vs_lo = t6$sv_lo, vs_hi = t6$sv_hi), "model_transfer")
p <- src("pairs"); out(p[p$site_left_out %in% names(NAMES) | p$site_left_out == "none" | grepl("Manchester|Casa|Rock|DeKalb", p$site_left_out), c("site_left_out", "pairs", "first", "second", "difference", "lo", "hi", "pairs_lower")], "model_transfer_differences")
q <- src("midpoint"); q <- q[q$version == "main" & q$model == 1, ]
out(data.frame(growth = q$growth, midpoint_um = q$D50, relative_error = q$relative_RMSE, lo = q$refit_lo, hi = q$refit_hi, best = q$best, lowest = q$lowest_refit, highest = q$highest_refit), "small_particles")
z <- src("by_place"); z <- z[z$version == "main" & z$model == 1 & z$growth, ]                                              # midpoint at each place, with particle growth
out(data.frame(site = nm(z$site), days = z$days, best = z$best, lowest = z$lowest_refit, highest = z$highest_refit), "small_particles_by_place")
q <- src("recovery"); names(q) <- gsub("[.]", "_", names(q)); out(q[q$true_midpoint == .25, ], "small_particles_simulation")

q <- src("dry"); q <- q[q$version == "hours, PurpleAir at least 0.5" & q$kappa == "all" & q$site == "All (6 places)", ]     # error reduction without the attenuation, by humidity at the laser
out(data.frame(laser_humidity = q$laser_RH, hours = q$hours, error_reduction = q$gain, lo = q$refit_lo, hi = q$refit_hi, expected_from_growth = q[["expected: Figure 5 + growth"]]), "small_particles_by_humidity")
one <- function(k, group) { x <- src(k); x <- x[x$true_midpoint == "0.25", ]; z <- x[x$case == "noise only", ]; x <- x[x$case == "Final: instrument-specific size errors", ]
  data.frame(site = if (group) "Combined" else nm(x$site), median_estimate = x$median, lo = x$lo, hi = x$hi, at_or_below_0_20 = x[["at_or_below_0.20"]], noise_only_at_or_below_0_20 = z[["at_or_below_0.20"]][if (group) 1 else match(x$site, z$site)]) }
out(rbind(one("errors_all", TRUE), one("errors_one", FALSE)), "small_particles_supported_errors")                          # simulations with diameter errors in a plausible range for each instrument
x <- src("errors_all"); x <- x[x$true_midpoint == "0.25" & grepl("common error", x$case), ]                                 # the same diameter error in every instrument
out(data.frame(true_over_reported = as.numeric(sub(".* ", "", x$case)), median_estimate = x$median, lo = x$lo, hi = x$hi, at_or_below_0_20 = x[["at_or_below_0.20"]]), "small_particles_shared_error")

## Better optical models: prediction of PurpleAir readings and local calibration, as changes from the physical model
q <- src("optics"); q <- q[q$place %in% c("ASCENT, mean of three stations", "Manchester", "London") & q$measure %in% c("R2, ln PurpleAir", "MAE, local calibration") & grepl("^(B|C|D|E|E0):", q$row), ]
out(data.frame(site = ifelse(grepl("ASCENT", q$place), "Three US stations", q$place), measure = ifelse(grepl("^R2", q$measure), "readings_explained", "calibration_error"), model = sub("^[A-Z0-9]+: ", "", q$row),
  value = q$value, change = q$change_from_A, lo = q$A_lo, hi = q$A_hi), "optical_models_and_calibration")

## Explaining the bias and correcting it
ADD <- c(M2 = "Particle size", M3 = "Composition", M4 = "Size and composition"); u <- src("uk_models"); w <- src("us_models")
US_DAYS <- 159 + 161 + 213                                                                                                # days at Look Rock, Rubidoux and South DeKalb; the result file does not hold them
iv <- src("us_intervals"); iv <- iv[iv$site == "Mean" & iv$model != "M1", ]                                               # 95% intervals with every model refitted in each resample
iv <- data.frame(site = "Three US stations", days = US_DAYS, question = c(R2 = "explain", MAE = "correct")[iv$measure], model = iv$model, change = iv$change_from_M1, lo = iv$change_lo, hi = iv$change_hi)
for (k in c("London", "Manchester")) { x <- u[u$case == c(London = "London, main", Manchester = "Manchester, same terms")[[k]] & u$model != "M1", ]
  iv <- rbind(iv, data.frame(site = k, days = x$days, question = "explain", model = x$model, change = x$dR2, lo = x$dR2_lo, hi = x$dR2_hi), data.frame(site = k, days = x$days, question = "correct", model = x$model, change = x$dMAE, lo = x$dMAE_lo, hi = x$dMAE_hi)) }
level <- function(site, question, model) {                                                                                 # error or variation explained by model M1 to M4
  if (site == "Three US stations") { x <- w[w$test == "Months held out" & w$site == "Mean" & w$question == c(explain = "Explain", correct = "Calibrate")[[question]], ]
    return(if (model == "M1") x$weather_alone[1] else x$with_added[x$added == c(M2 = "+ size", M3 = "+ composition", M4 = "+ both")[[model]]]) }
  u[u$case == c(London = "London, main", Manchester = "Manchester, same terms")[[site]] & u$model == model, c(explain = "R2_bias", correct = "MAE")[[question]]] }
e <- data.frame(site = iv$site, days = iv$days, added = ADD[iv$model], question = iv$question, without = mapply(level, iv$site, iv$question, "M1"), with = mapply(level, iv$site, iv$question, iv$model), change = iv$change, lo = iv$lo, hi = iv$hi)
if (any(abs(e$with - e$without - e$change) > 5e-4)) stop("The interval table does not match the result files. Rerun the script that makes it.")
out(e[order(e$question != "explain", match(e$site, c("Three US stations", "Manchester", "London"))), ], "explain_and_correct")

q <- src("man_all"); q <- q[grepl("(main)", q$version, fixed = TRUE) & q$measure == "MAE_calibration", ]; z <- q[q$model == "M4", ]                     # Manchester on all its days, with outdoor weather
out(data.frame(days = z$days, without = q$value[q$model == "M1"], with = z$value, change = z$change_from_M1, lo = z$change_lo, hi = z$change_hi), "manchester_all_days")

## Corrections used at other places
f <- src("us_sites"); f <- f[f$set == "Main", ]; lab <- c("Uncorrected" = "No correction", "EPA correction" = "US EPA correction", "+ humidity, temp." = "Calibration from other stations", "+ core composition" = "Same, with composition")
f <- f[f$model %in% names(lab), ]
one <- function(d, case, to, from) { x <- d[d$case == case, ]; g <- x[x$model == "M1", ]; epa <- "MAE_EPA" %in% names(g); data.frame(used_at = to, fitted_at = from, days = g$test_days, method = c(lab[["Uncorrected"]], if (epa) lab[["EPA correction"]], lab[["+ humidity, temp."]], lab[["+ core composition"]], "Calibration fitted locally"),
  error = c(g$MAE_uncorrected, if (epa) g$MAE_EPA, g$MAE, x$MAE[x$model == "M3"], g$MAE_local_M1)) }
v <- src("us_to_uk"); y <- src("uk_swap"); US3 <- "Three US stations"
cr <- rbind(data.frame(used_at = NAMES[f$site], fitted_at = "The other four US stations", days = f$n, method = lab[f$model], error = f$MAE),
  one(y, "Manchester to London", "London", "Manchester"), one(y, "London to Manchester", "Manchester", "London"), one(v, "ASCENT to London", "London", US3), one(v, "ASCENT to Manchester", "Manchester", US3),
  one(v, "ASCENT without Rubidoux to London", "London", "US stations without Rubidoux"), one(v, "ASCENT without LookRock to London", "London", "US stations without Look Rock"),
  one(v, "ASCENT without Rubidoux to Manchester", "Manchester", "US stations without Rubidoux"), one(v, "ASCENT without LookRock to Manchester", "Manchester", "US stations without Look Rock"))
out(cr, "corrections_elsewhere")
h <- src("humidity"); h <- h[(h$with == "EPA_checked" & h$against == "EPA_original") | (h$with == "M1_checked" & h$against == "M1_original"), ]
h <- data.frame(site = h$site, days = h$days, change_made = c(EPA_checked = "US EPA correction", M1_checked = "Calibration fitted locally")[h$with],
  error_before = h$MAE_against, error_after = h$MAE_with, change = h$change, lo = h$lo, hi = h$hi)
out(h, "humidity_sensors")

## State of each table, shown on the site: "current", or "preliminary" for results under review, with the reason as the note. "preliminary" puts a mark beside every figure that uses the table.
## The dates come from tools/result_dates.csv, which holds the MD5 sum of every result file and the day on which its values last changed. File times are not used, because a new
## copy of the repository resets them. A file whose content differs from the recorded sum gets the date of today (or DATE=YYYY-MM-DD) and is recorded again.
RD <- read.csv("tools/result_dates.csv", colClasses = "character"); now <- function(k) { for (i in k) { m <- unname(tools::md5sum(find_file(i))); j <- match(i, RD$result)
  if (is.na(j)) { RD[nrow(RD) + 1, ] <<- c(i, SRC[[i]][1], NA, NA); j <- nrow(RD) }; if (!identical(RD$md5[j], m)) { RD$md5[j] <<- m; RD$date[j] <<- Sys.getenv("DATE", format(Sys.Date())); cat("New values:", i, "\n") } }; max(RD$date[match(k, RD$result)]) }
st <- function(table, about, state, k, note = "") data.frame(table, about, state, results_from = if (is.null(k)) "" else now(k), note)
out(rbind(
  st("sites", "Measuring stations, daily PurpleAir/reference ratio and composition", "current", c("ratio", "mix")),
  st("typical_sizes", "Typical particle sizes at five stations", "current", "sizes"),
  st("response_curve", "Modeled response of the sensor to particles of one size", "current", NULL, "Calculated from published values"),
  st("model_local", "Test of the physical model at six stations", "current", "local", "Exploratory"),
  st("model_transfer", "Physical model moved between stations", "current", c("transfer", "pairs"), "Exploratory"),
  st("small_particles", "Response to small particles", "current", c("midpoint", "recovery"), "Exploratory"),
  st("small_particles_by_place", "Response to small particles at each location", "current", "by_place", "Exploratory"),
  st("small_particles_by_humidity", "Response to small particles in dry and humid air", "current", "dry", "Exploratory"),
  st("small_particles_supported_errors", "Simulations with diameter errors supported for each instrument", "current", c("errors_all", "errors_one"), "Exploratory"),
  st("optical_models_and_calibration", "Better optical models and calibration error", "current", "optics", "Exploratory"),
  st("explain_and_correct", "Explaining the error and correcting it", "current", c("uk_models", "us_models", "us_intervals"), "UK comparisons exploratory"),
  st("manchester_all_days", "Correcting the error at Manchester on all its days", "current", "man_all", "Exploratory"),
  st("corrections_elsewhere", "Corrections used at other places", "current", c("us_sites", "uk_swap", "us_to_uk"), "UK comparisons exploratory"),
  st("humidity_sensors", "Effect of faulty humidity sensors", "current", "humidity", "Severe fault at one site")), "status")
write.csv(RD, "tools/result_dates.csv", row.names = FALSE)
for (f in list.files("data", "csv$", full.names = TRUE)) { d <- read.csv(f, check.names = FALSE); bad <- grep("^(day|date|time|hour|month|sensor|monitor)$", names(d), value = TRUE)
  if (length(bad)) stop(f, " has a column that may hold daily or monitor data: ", bad); if (nrow(d) > 1000 && basename(f) != "outlines.csv") stop(f, " is longer than a summary table") }
cat("Tables written:\n"); print(sapply(list.files("data", "csv$", full.names = TRUE), function(f) nrow(read.csv(f))))
