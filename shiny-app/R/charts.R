# Charts. Every function takes narrow = TRUE on small screens and returns list(plot, points).
INK <- "#191919"; INK2 <- "#5c5c5c"; GRID <- "#e6e6e6"
BLUE <- "#257de0"; ORANGE <- "#f47230"; AQUA <- "#00b894"; DARK <- "#3d3d3d"
look <- function() theme_minimal(base_size = 13) + theme(text = element_text(colour = INK), axis.text = element_text(colour = INK2, size = 11), axis.text.y = element_text(colour = INK, size = 11.5), axis.title = element_text(colour = INK2, size = 11.5),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = .35), panel.grid.major.y = element_blank(), legend.position = "top", legend.justification = "left", legend.location = "plot", legend.title = element_blank(),
  legend.text = element_text(size = 11.5), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 14, 4, 4), plot.title.position = "plot", legend.key.width = unit(18, "pt"))
legend_rows <- function(narrow, n = 1) guides(colour = guide_legend(ncol = if (narrow) 1 else NULL), shape = guide_legend(ncol = if (narrow) 1 else NULL), fill = guide_legend(ncol = if (narrow) 1 else NULL))
rows_of <- function(x) { u <- unique(x); setNames(rev(seq_along(u)), u) }                                      # first item on top
y_rows <- function(r) scale_y_continuous(breaks = unname(r), labels = names(r), limits = c(.45, max(r) + .55), expand = c(0, 0))
minus_axis <- function(x) minus(format(x, trim = TRUE, drop0trailing = TRUE))
wrap_names <- function(x, narrow) if (narrow) vapply(x, function(s) paste(strwrap(s, 15), collapse = "\n"), "") else x
DOT <- 3.6

# Overview: error without and with the US EPA correction
chart_before_after <- function(narrow = FALSE) {
  d <- overview_errors(); r <- rows_of(d$used_at); d$y <- r[d$used_at]
  l <- rbind(data.frame(x = d$before, y = d$y, k = "Reading as reported"), data.frame(x = d$after, y = d$y, k = "After the US EPA correction")); l$k <- factor(l$k, unique(l$k))
  pts <- rbind(data.frame(x = d$before, y = d$y), data.frame(x = d$after, y = d$y)); pts$tip <- rep(tip_html(d$used_at, `As reported` = paste(num(d$before), UNIT), `After correction` = paste(num(d$after), UNIT), Days = d$days), 2)
  p <- ggplot(l, aes(x, y)) + geom_segment(data = d, aes(x = before, xend = after, y = y, yend = y), colour = "#c9c9c9", linewidth = 1.4) + geom_point(aes(colour = k), size = DOT + .6) +
    scale_colour_manual(values = c(ORANGE, BLUE)) + scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .05))) + y_rows(r) + labs(x = paste0("Average error (", UNIT, ")"), y = NULL) + look() + legend_rows(narrow)
  list(plot = p, points = pts)
}

# Where we measured
site_role <- function(d) factor(ifelse(grepl("sizes", d$used) & grepl("composition", d$used), "Sizes and composition", ifelse(grepl("sizes", d$used), "Particle sizes", "Composition")), c("Sizes and composition", "Particle sizes", "Composition"))
chart_map <- function(country, chosen, narrow = FALSE) {
  s <- pick(TAB$sites, country = country); s$role <- site_role(s); s$x <- s$lon; s$y <- s$lat; s$tip <- paste0("<strong>", s$site, "</strong><br>", s$place, "<br>", s$role)
  left <- if (country == "US") c("Queens College", "Table Mountain", "Look Rock", "Lawrenceville") else c("Manchester", "London")
  s$h <- ifelse(s$site %in% left, 1.3, -.3); s$v <- .5; s$v[s$site == "Table Mountain"] <- -.4; s$v[s$site == "Denver La Casa"] <- 1.2; s$h[s$site == "Queens College"] <- .85; s$v[s$site == "Queens College"] <- 2
  p <- ggplot(s, aes(x, y)) + geom_polygon(data = pick(TAB$outlines, country = country), aes(lon, lat, group = group), fill = "#f1f1ee", colour = "#cfcfca", linewidth = .3) +
    geom_point(data = pick(s, site = chosen), size = 6, shape = 21, colour = INK, fill = NA, stroke = .9) + geom_point(aes(colour = role, shape = role), size = 3.4, show.legend = TRUE) +
    geom_text(aes(label = if (narrow) sub("Denver ", "", site) else site, hjust = h, vjust = v), size = if (narrow) 3 else 3.7, colour = INK) + scale_colour_manual(values = c(BLUE, ORANGE, AQUA), drop = FALSE) + scale_shape_manual(values = c(16, 17, 15), drop = FALSE) +
    coord_quickmap(xlim = if (country == "UK") c(-8.3, 2.4), ylim = if (country == "UK") c(49.9, 59), clip = "off") + look() + theme(axis.text = element_blank(), axis.text.y = element_blank(), axis.title = element_blank(), panel.grid.major = element_blank(), legend.position = if (country == "US") "top" else "none") + legend_rows(narrow)
  list(plot = p, points = s)
}
sites_with_ratio <- function() { d <- TAB$sites[!is.na(TAB$sites$ratio_median), ]; d[order(d$country != "US", -d$ratio_median), ] }
chart_ratio <- function(chosen, narrow = FALSE) {
  d <- sites_with_ratio(); r <- rows_of(d$site); d$y <- r[d$site]; d$x <- d$ratio_median
  d$tip <- tip_html(d$site, Median = paste(num(d$ratio_median, 2), "times the reference"), `Middle half of days` = paste(num(d$ratio_q25, 2), "to", num(d$ratio_q75, 2)), `9 in 10 days` = paste(num(d$ratio_q05, 2), "to", num(d$ratio_q95, 2)), Days = d$days)
  p <- ggplot(d, aes(x, y)) + geom_vline(xintercept = 1, colour = INK2, linetype = "42", linewidth = .6) + geom_segment(aes(x = ratio_q05, xend = ratio_q95, yend = y), colour = "#9dc8f7", linewidth = .9) + geom_segment(aes(x = ratio_q25, xend = ratio_q75, yend = y), colour = BLUE, linewidth = 4.2) +
    geom_point(shape = 21, size = 4.2, fill = "white", colour = INK, stroke = 1.1) + annotate("text", x = 1, y = max(r) + .5, label = if (narrow) "Equal" else "Same as the reference", hjust = -.04, size = 3.5, colour = INK2) +
    scale_x_continuous(trans = "log2", breaks = c(.5, 1, 1.5, 2), labels = if (narrow) c("0.5", "1", "", "2") else c("0.5", "1", "1.5", "2")) + scale_y_continuous(breaks = unname(r), labels = names(r), limits = c(.45, max(r) + .75), expand = c(0, 0)) + labs(x = if (narrow) "Reading / reference" else "PurpleAir reading divided by the reference", y = NULL) + look()
  list(plot = p, points = d)
}
chart_mix <- function(narrow = FALSE) {
  d <- sites_with_ratio(); r <- rows_of(d$site); k <- c(`Organic aerosol` = "organics", Sulfate = "sulfate", Nitrate = "nitrate")
  l <- do.call(rbind, lapply(seq_along(k), function(i) data.frame(site = d$site, y = r[d$site], part = names(k)[i], v = d[[k[i]]], from = if (i > 1) rowSums(d[k[seq_len(i - 1)]]) else 0)))
  l$x <- 100 * (l$from + l$v / 2); l$part <- factor(l$part, rev(names(k))); l$tip <- paste0("<strong>", l$site, "</strong><br>", l$part, ": ", pct(l$v))
  p <- ggplot(l, aes(100 * v, y, fill = part)) + geom_col(orientation = "y", width = .58, colour = "white", linewidth = .9) + geom_text(data = l[l$v > (if (narrow) .125 else .1), ], aes(x = x, label = pct(v)), size = 3.5, colour = ifelse(l$part[l$v > (if (narrow) .125 else .1)] == "Organic aerosol", "white", INK)) +
    scale_fill_manual(values = c(`Organic aerosol` = "#1757ac", Sulfate = ORANGE, Nitrate = AQUA), breaks = names(k)) + scale_x_continuous(expand = expansion(mult = c(0, .02)), labels = function(v) paste0(v, "%")) + y_rows(r) + labs(x = "Average share by mass", y = NULL) + look() + legend_rows(FALSE)
  list(plot = p, points = l)
}

# What the sensor sees
x_diameter <- function(lim = c(.05, 5)) scale_x_log10(breaks = c(.05, .1, .2, .3, .5, 1, 2.5, 5), labels = c("0.05", "0.1", "0.2", "", "0.5", "1", "2.5", "5"), limits = lim, expand = expansion(mult = .01))
chart_response <- function(diameter, narrow = FALSE) {
  d <- TAB$response_curve; m <- max(d$with_loss); k <- c("Published response (Figure 5 approximation)" = "with_loss", "No additional small-particle attenuation" = "without_loss")
  l <- do.call(rbind, lapply(names(k), function(n) data.frame(x = d$diameter_um, y = 100 * d[[k[n]]] / m, series = n))); l$series <- factor(l$series, names(k))
  l$tip <- tip_html(paste(formatC(l$x, digits = 2, format = "fg", flag = "#"), UM), Response = paste0(num(l$y, 0), "% of the peak"))
  short <- if (narrow) sub(" (", "\n(", names(k), fixed = TRUE) else names(k)
  here <- l[l$series == names(k)[1], ]; here <- here[which.min(abs(log(here$x / diameter))), ]
  p <- ggplot(l, aes(x, y, colour = series, linetype = series)) + geom_vline(xintercept = diameter, colour = "#b9b9b9", linewidth = .5) + geom_line(linewidth = 1) + geom_point(data = here, size = 5, shape = 21, fill = BLUE, colour = "white", stroke = 1.2, show.legend = FALSE) +
    scale_colour_manual(values = c(BLUE, ORANGE), labels = short) + scale_linetype_manual(values = c("solid", "31"), labels = short) + x_diameter() + scale_y_continuous(expand = expansion(mult = c(.01, .06)), labels = function(v) paste0(v, "%")) +
    labs(x = paste0("Particle diameter (", UM, ")"), y = "Response, % of the peak") + look() + theme(panel.grid.major.y = element_line(colour = GRID, linewidth = .35), panel.grid.major.x = element_blank()) + guides(colour = guide_legend(ncol = if (narrow) 1 else 2), linetype = guide_legend(ncol = if (narrow) 1 else 2))
  list(plot = p, points = l)
}
response_at <- function(x, column = "with_loss") approx(log(TAB$response_curve$diameter_um), TAB$response_curve[[column]], log(x), rule = 2)$y
chart_seen <- function(site, narrow = FALSE) {
  d <- pick(TAB$typical_sizes, site = site); s <- d$volume_share * response_at(d$diameter_um); k <- c("Particle volume", "Predicted optical signal")
  l <- rbind(data.frame(x = d$diameter_um, y = d$volume_share / sum(d$volume_share), series = k[1]), data.frame(x = d$diameter_um, y = s / sum(s), series = k[2])); l$series <- factor(l$series, k); l$y <- 100 * l$y
  l$tip <- tip_html(paste(formatC(l$x, digits = 2, format = "fg", flag = "#"), UM), Share = paste0(num(l$y, 1), "%"))
  p <- ggplot(l, aes(x, y, colour = series, fill = series)) + geom_area(position = "identity", alpha = .12, linewidth = 1) + scale_colour_manual(values = c(AQUA, BLUE)) + scale_fill_manual(values = c(AQUA, BLUE)) +
    scale_x_log10(breaks = c(.05, .1, .2, .3, .5), expand = expansion(mult = .01)) + scale_y_continuous(expand = expansion(mult = c(0, .06)), labels = function(v) paste0(v, "%")) + labs(x = paste0("Particle diameter (", UM, ")"), y = "Share per size step") + look() +
    theme(panel.grid.major.y = element_line(colour = GRID, linewidth = .35), panel.grid.major.x = element_blank()) + guides(colour = guide_legend(ncol = if (narrow) 1 else 2), fill = guide_legend(ncol = if (narrow) 1 else 2))
  list(plot = p, points = l)
}
# Signal per unit of particle volume below 2.5 um for a mix centered on one diameter (lognormal volume distribution)
mix_signal <- function(center, spread) { d <- TAB$response_curve; d <- d[d$diameter_um <= 2.5, ]; w <- dnorm(log(d$diameter_um), log(center), log(spread)); sum(w * d$with_loss) / sum(w) }
REF_MIX <- c(center = .35, spread = 1.7)
chart_mixes <- function(center, spread, narrow = FALSE) {
  d <- TAB$response_curve$diameter_um; d <- d[d <= 2.5]; k <- c("Your distribution", "Comparison"); f <- function(c0, s0) { w <- dnorm(log(d), log(c0), log(s0)); 100 * w / sum(w) }
  l <- rbind(data.frame(x = d, y = f(center, spread), series = k[1]), data.frame(x = d, y = f(REF_MIX[["center"]], REF_MIX[["spread"]]), series = k[2])); l$series <- factor(l$series, k)
  l$tip <- tip_html(paste(formatC(l$x, digits = 2, format = "fg", flag = "#"), UM), Share = paste0(num(l$y, 1), "%"))
  p <- ggplot(l, aes(x, y, colour = series, fill = series)) + geom_area(position = "identity", alpha = .12, linewidth = 1) + scale_colour_manual(values = c(BLUE, "#8a8a8a")) + scale_fill_manual(values = c(BLUE, "#8a8a8a")) + x_diameter(c(.05, 2.5)) + scale_y_continuous(expand = expansion(mult = c(0, .06)), labels = NULL) +
    labs(x = paste0("Particle diameter (", UM, ")"), y = "Share of particle volume") + look() + theme(panel.grid.major.x = element_blank()) + legend_rows(FALSE)
  list(plot = p, points = l)
}

# Testing the physics
PRED <- c("Total particle volume", "Physical model", "Physical model without additional attenuation")
chart_local <- function(narrow = FALSE) {
  d <- pick(TAB$model_local, predictor = PRED); r <- rows_of(d$site); d$predictor <- factor(d$predictor, PRED); d$y <- r[d$site] + c(.2, 0, -.2)[d$predictor]; d$x <- 100 * d$explained
  d$tip <- tip_html(d$site, Predictor = d$predictor, `Variation explained` = pct(d$explained), Days = d$days); short <- if (narrow) c(PRED[1:2], "No additional attenuation") else PRED
  p <- ggplot(d, aes(x, y, colour = predictor, shape = predictor)) + geom_hline(yintercept = seq_along(r), colour = GRID, linewidth = .35) + geom_point(size = DOT) + scale_colour_manual(values = c(AQUA, BLUE, ORANGE), labels = short) + scale_shape_manual(values = c(15, 16, 17), labels = short) +
    scale_x_continuous(labels = function(v) paste0(v, "%")) + y_rows(r) + labs(x = if (narrow) "Variation explained" else "Variation in daily readings explained", y = NULL) + look() + legend_rows(narrow)
  list(plot = p, points = d)
}
chart_midpoint <- function(narrow = FALSE) {
  d <- TAB$small_particles; k <- c("Particle growth included" = TRUE, "Particle growth left out" = FALSE); d$series <- factor(names(k)[match(d$growth, k)], names(k)); d$x <- d$midpoint_um; d$y <- 100 * (d$relative_error - 1)
  d$tip <- tip_html(paste("Midpoint", num(d$x, 3), UM), Error = paste0(signed(d$y, 1), "%")); b <- d[d$growth & d$midpoint_um >= d$lowest & d$midpoint_um <= d$highest, ]
  p <- ggplot(d, aes(x, y, colour = series)) + annotate("rect", xmin = min(b$x), xmax = max(b$x), ymin = -Inf, ymax = Inf, fill = BLUE, alpha = .08) + geom_hline(yintercept = 0, colour = INK2, linewidth = .5) + geom_vline(xintercept = .25, colour = INK2, linetype = "42", linewidth = .6) +
    annotate("text", x = if (narrow) .247 else .253, y = 21, label = if (narrow) "Our recon-\nstruction" else "Our reconstruction\nof the published model", hjust = if (narrow) 1 else 0, vjust = 1, size = 3.5, colour = INK2, lineheight = .95) + geom_line(linewidth = 1) + geom_point(data = b[b$midpoint_um == b$best, ], size = 5, shape = 21, fill = BLUE, colour = "white", stroke = 1.2, show.legend = FALSE) +
    scale_colour_manual(values = c(BLUE, ORANGE)) + scale_y_continuous(labels = function(v) paste0(ifelse(v > 0, "+", ""), minus_axis(v), "%")) + scale_x_continuous(breaks = seq(.05, .3, .05)) +
    labs(x = paste0(if (narrow) "Midpoint (" else "Diameter at which the additional reduction reaches 50% (", UM, ")"), y = "Change in prediction error") + look() + theme(panel.grid.major.y = element_line(colour = GRID, linewidth = .35), panel.grid.major.x = element_blank()) + legend_rows(narrow)
  list(plot = p, points = d)
}
six_order <- c("Rubidoux", "Look Rock", "South DeKalb", "Denver La Casa", "Manchester", "London")
chart_transfer <- function(offset_removed, predictor, narrow = FALSE) {
  d <- pick(TAB$model_transfer, predictor = predictor, weather_terms = FALSE); d$v <- if (offset_removed) d$error_offset_removed else d$error_unchanged
  own <- d[!duplicated(d$used_at), ]; own$fitted_at <- own$used_at; own$v <- own$error_fitted_locally; d <- rbind(d, own); d$own <- d$fitted_at == d$used_at
  d$x <- match(d$fitted_at, six_order); d$y <- 7 - match(d$used_at, six_order); d$tip <- tip_html(ifelse(d$own, paste(d$used_at, "with its own fit"), paste0("Fitted at ", d$fitted_at, ", used at ", d$used_at)), Error = num(d$v, 2)); lab <- wrap_names(six_order, TRUE); if (narrow) lab <- c("Rubi-\ndoux", "Look\nRock", "South\nDeKalb", "La\nCasa", "Man-\nchester", "Lon-\ndon")
  p <- ggplot(d, aes(x, y)) + geom_tile(aes(fill = pmin(v, 1.2)), colour = "white", linewidth = 1.2) + geom_tile(data = d[d$own, ], fill = NA, colour = INK, linewidth = .7, width = .94, height = .94) + geom_text(aes(label = num(v, 2)), colour = ifelse(d$v > .62, "white", INK), size = if (narrow) 3 else 3.9) +
    scale_fill_gradient(low = "#e4f0fe", high = "#0e3d7e", limits = c(0, 1.2)) + scale_x_continuous(breaks = 1:6, labels = lab, position = "top", expand = c(0, 0)) + scale_y_continuous(breaks = 6:1, labels = if (narrow) lab else six_order, expand = c(0, 0)) + labs(x = "Fitted at", y = "Used at") + look() +
    theme(legend.position = "none", panel.grid.major = element_blank(), axis.text.x = element_text(colour = INK, size = if (narrow) 9 else 11))
  list(plot = p, points = d)
}

# Explaining and correcting
ADDED <- c("Particle size", "Composition", "Size and composition")
chart_added <- function(question, narrow = FALSE) {
  d <- pick(TAB$explain_and_correct, question = question); k <- if (question == "explain") 100 else 1; r <- rows_of(d$site); d$added <- factor(d$added, ADDED); d$y <- r[d$site] + c(.24, 0, -.24)[d$added]; for (v in c("change", "lo", "hi")) d[[v]] <- k * d[[v]]; d$x <- d$change
  dg <- if (question == "explain") 0 else 2; unit <- if (question == "explain") "points" else UNIT
  d$tip <- tip_html(d$site, Added = d$added, Change = paste(signed(d$change, dg), unit), `95% interval` = paste(num(d$lo, dg), "to", num(d$hi, dg)))
  p <- ggplot(d, aes(x, y, colour = added, shape = added)) + geom_vline(xintercept = 0, colour = INK2, linewidth = .6) + geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = .9) + geom_point(size = DOT) + scale_colour_manual(values = c(BLUE, ORANGE, DARK)) + scale_shape_manual(values = c(16, 15, 17)) +
    scale_x_continuous(labels = function(v) paste0(ifelse(v > 0, "+", ""), minus_axis(v))) + scale_y_continuous(breaks = unname(r), labels = wrap_names(names(r), TRUE), limits = c(.45, max(r) + .55), expand = c(0, 0)) +
    labs(x = if (question == "explain") { if (narrow) "Change (percentage points)" else "Change in variation explained (percentage points)" } else paste0("Change in average error (", UNIT, ")"), y = NULL) + look() + legend_rows(narrow)
  list(plot = p, points = d)
}

# Overview: bias explained and calibration error, before and after adding particle size and composition
matched <- function(question) { d <- pick(TAB$explain_and_correct, question = question, added = "Size and composition"); d$clear <- d$lo > 0 | d$hi < 0; d }
matched_text <- function(question) { d <- matched(question); f <- function(x) if (question == "explain") pct(x) else num(x, 2); paste0(d$site, " ", f(d$without), " to ", f(d$with), ifelse(d$clear, "", " (not clear)")) }
chart_matched <- function(question, narrow = FALSE) {
  d <- matched(question); k <- if (question == "explain") 100 else 1; r <- rows_of(d$site); d$y <- r[d$site]; d$from <- k * d$without; d$to <- k * d$with; show <- function(x) if (question == "explain") pct(x) else num(x, 2)
  d$state <- factor(ifelse(d$clear, "Clear change", "Not clear"), c("Clear change", "Not clear")); d$label <- paste0(show(d$without), " \u2192 ", show(d$with)); low <- min(d$from, d$to); wide <- max(d$from, d$to) - low
  tip <- tip_html(d$site, Before = show(d$without), After = show(d$with), Change = ifelse(d$clear, "clear", "not clear"), Days = d$days); pts <- rbind(data.frame(x = d$from, y = d$y, tip = tip), data.frame(x = d$to, y = d$y, tip = tip))
  p <- ggplot(d, aes(colour = state)) + geom_segment(aes(x = from, xend = to, y = y, yend = y, linetype = state), linewidth = 1) + geom_point(aes(x = from, y = y), shape = 21, fill = "white", size = DOT, stroke = 1.2) + geom_point(aes(x = to, y = y), size = DOT + .4) +
    geom_text(aes(x = (from + to) / 2, y = y + .36, label = label), size = 3.7, colour = INK, show.legend = FALSE) + scale_colour_manual(values = c(`Clear change` = BLUE, `Not clear` = "#8a8a8a"), drop = FALSE) + scale_linetype_manual(values = c(`Clear change` = "solid", `Not clear` = "22"), drop = FALSE) +
    scale_x_continuous(limits = c(low - .16 * wide, low + 1.16 * wide), labels = if (question == "explain") function(v) paste0(v, "%") else function(v) formatC(v, digits = 1, format = "f")) + scale_y_continuous(breaks = unname(r), labels = wrap_names(names(r), TRUE), limits = c(.6, max(r) + .65), expand = c(0, 0)) +
    labs(x = if (question == "explain") "Variation in bias explained" else paste0("Average error (", UNIT, ")"), y = NULL) + look()
  list(plot = p, points = pts)
}

# Overview: three air samples with the same total particle volume, drawn to scale
sample_circles <- function(n, radius, size = 200) {
  cols <- ceiling(sqrt(n)); step <- (size - 2 * radius) / max(cols, 1); i <- seq_len(n) - 1; rows <- ceiling(n / cols); shake <- function(k) { v <- sin((i + 1) * k) * 43758.5453; v - floor(v) - .5 }; room <- if (n == 1) 0 else max(0, step - 2 * radius)
  x <- radius + step * (i %% cols + .5) + room * shake(12.9898); y <- size / 2 + step * (i %/% cols - (rows - 1) / 2) + room * shake(78.233)
  sprintf("<svg viewBox='0 0 %d %d' role='img' aria-label='%s'><rect width='%d' height='%d' rx='6' fill='#f5f8fc'/><path d='%s' stroke='%s' stroke-width='%.2f' stroke-linecap='round' fill='none'/></svg>", size, size, paste(format(n, big.mark = ","), if (n == 1) "particle" else "particles"), size, size, paste0(sprintf("M%.1f %.1fh0", x, y), collapse = ""), BLUE, 2 * radius)
}
RESPONSES <- c("Published response (Figure 5 approximation)" = "with_loss", "No additional small-particle attenuation" = "without_loss", "Response estimated from our field measurements" = "estimated_loss")
SAMPLES <- c("Smallest particles" = .15, "Small particles" = .20, "Intermediate particles" = .40, "Large particle" = 1.50); FOCUS <- 2; COMPARED_WITH <- .40
relative_signal <- function(d, response) response_at(d, response) / response_at(COMPARED_WITH, response)
share_text <- function(x) if (x < .01) "less than 1%" else pct(x)
sample_figure <- function(largest = 26) {
  d <- unname(SAMPLES); n <- round((max(d) / d)^3)
  one <- function(i) div(class = paste("sample", if (i == FOCUS) "focus"), strong(names(SAMPLES)[i]), div(class = "sample-size", paste(num(d[i], 2), UM)), HTML(sample_circles(n[i], largest * d[i] / max(d))),
    div(paste(format(n[i], big.mark = ","), if (n[i] == 1) "particle" else "particles")), uiOutput(paste0("signal_", i)), if (i == FOCUS) div(class = "focus-note", "The models differ most here"))
  tagList(h3(class = "figure-title", "Four air samples with the same total particle volume"),
    div(class = "choose", radioButtons("response_model", "Choose a model", RESPONSES)), div(class = "samples", lapply(seq_along(d), one)),
    p(class = "chart-note", strong("What the percentages mean."), " Each bar shows the modeled light signal that the sensor records from particles of one size, divided by the signal from the same total volume of ", num(COMPARED_WITH, 2), " ", UM, " particles. Assuming equal particle density, the samples also contain the same particle mass, so this is also the relative signal per unit mass. It is not the share of particles that the sensor detects."),
    p(strong("Why does the difference matter?"), " At ", num(d[FOCUS], 2), " ", UM, ", our fitted model predicts a substantially stronger response than the published curve suggests. At ", num(d[1], 2), " ", UM, ", both models predict very little signal. Our findings suggest that the sensor may respond more strongly to small particles than previously assumed, although particle growth and uncertainty in measured diameters could also explain some of this difference."),
    tags$details(class = "chart-table", tags$summary("Compare the three models"), div(class = "table-wrap plain", tableOutput("response_table")), response_notes()))
}
signal_bar <- function(i, response) { a <- relative_signal(SAMPLES[[i]], response); tagList(div(class = "bar", div(style = paste0("width:", round(100 * a, 1), "%"))), div("Predicted relative signal: ", strong(class = "keep", share_text(a)))) }
response_table <- function() { o <- data.frame(names(RESPONSES), lapply(SAMPLES, function(d) sub("less than ", "<", vapply(RESPONSES, function(k) share_text(relative_signal(d, k)), ""))), check.names = FALSE); names(o) <- c("Predicted relative signal at", paste(num(unname(SAMPLES), 2), "&micro;m")); o }
response_notes <- function() {
  at_midpoint <- function(m, d = SAMPLES[[FOCUS]]) { share_text(relative_signal(d, "without_loss") * plogis((d - m) / .01)) }
  tagList(p(class = "chart-note", strong(names(RESPONSES)[1]), " is our reconstruction of the published model, based on Figure 5 of Ouimette et al. (2024). It assumes an additional loss of signal below 0.30 ", UM, "."),
    p(class = "chart-note", strong(names(RESPONSES)[2]), " removes this loss. Small particles still scatter less light per unit volume."),
    p(class = "chart-note", strong(names(RESPONSES)[3]), " assumes that half of the expected signal is retained at ", num(V$mid, 2), " ", UM, ". We estimated this midpoint from all locations together, with water uptake included. Midpoints from ", num(V$mid_lo, 2), " to ", num(V$mid_hi, 3), " ", UM, " performed similarly and would give ", at_midpoint(V$mid_hi), " to ", at_midpoint(V$mid_lo), " at ", num(SAMPLES[[FOCUS]], 2), " ", UM, " and ", at_midpoint(V$mid_hi, SAMPLES[[1]]), " to ", at_midpoint(V$mid_lo, SAMPLES[[1]]), " at ", num(SAMPLES[[1]], 2), " ", UM, ". A model without additional attenuation also performed similarly."),
    p(class = "chart-note", "Circle sizes and particle numbers are to scale. The diameters are those of the particles as they cross the laser, so the figure adds no water uptake."))
}

# Corrections used elsewhere
METHOD <- c("US EPA correction", "Calibration from other stations", "Same, with composition", "Calibration fitted locally")
elsewhere_rows <- function(group) { d <- TAB$corrections_elsewhere; d <- if (group == "US") pick(d, fitted_at = "The other four US stations") else pick(d, fitted_at = c("Manchester", "London", "Three US stations")); d$row <- if (group == "US") d$used_at else paste0(d$used_at, ", from ", sub("Three US", "three US", d$fitted_at)); d }
chart_elsewhere <- function(group, narrow = FALSE) {
  d <- pick(elsewhere_rows(group), method = METHOD); r <- rows_of(d$row); d$method <- factor(d$method, METHOD); d$y <- r[d$row]; d$x <- d$error; d$tip <- tip_html(d$row, Method = d$method, Error = paste(num(d$error, 2), UNIT), Days = d$days); s <- do.call(rbind, lapply(split(d, d$row), function(z) data.frame(y = z$y[1], lo = min(z$x), hi = max(z$x))))
  p <- ggplot(d, aes(x, y)) + geom_segment(data = s, aes(x = lo, xend = hi, y = y, yend = y), colour = "#d5d5d5", linewidth = 1.2) + geom_point(aes(colour = method, shape = method), size = DOT, stroke = 1.3) + scale_colour_manual(values = setNames(c(BLUE, ORANGE, AQUA, DARK), METHOD), breaks = intersect(METHOD, d$method)) + scale_shape_manual(values = setNames(c(16, 15, 17, 1), METHOD), breaks = intersect(METHOD, d$method)) +
    scale_x_continuous(limits = c(0, max(5, d$x)), expand = expansion(mult = c(0, .03))) + scale_y_continuous(breaks = unname(r), labels = wrap_names(names(r), narrow), limits = c(.45, max(r) + .55), expand = c(0, 0)) + labs(x = paste0("Average error (", UNIT, ")"), y = NULL) + look() + guides(colour = guide_legend(ncol = if (narrow) 1 else 2), shape = guide_legend(ncol = if (narrow) 1 else 2))
  list(plot = p, points = d)
}
chart_which_stations <- function(narrow = FALSE) {
  d <- pick(TAB$corrections_elsewhere, method = METHOD[2], fitted_at = c("Three US stations", "US stations without Rubidoux", "US stations without Look Rock")); r <- rows_of(d$fitted_at); d$y <- r[d$fitted_at] + ifelse(d$used_at == "London", .12, -.12); d$x <- d$error
  d$tip <- tip_html(d$fitted_at, `Used in` = d$used_at, Error = paste(num(d$error, 2), UNIT))
  p <- ggplot(d, aes(x, y, colour = used_at, shape = used_at)) + geom_hline(yintercept = seq_along(r), colour = GRID, linewidth = .35) + geom_point(size = DOT + .4) + scale_colour_manual(values = c(London = BLUE, Manchester = ORANGE), labels = function(v) paste("Used in", v)) + scale_shape_manual(values = c(London = 16, Manchester = 15), labels = function(v) paste("Used in", v)) +
    scale_x_continuous(limits = c(0, 2.5), expand = expansion(mult = c(0, .03))) + scale_y_continuous(breaks = unname(r), labels = wrap_names(names(r), TRUE), limits = c(.45, max(r) + .55), expand = c(0, 0)) + labs(x = paste0("Average error (", UNIT, ")"), y = NULL) + look() + legend_rows(narrow)
  list(plot = p, points = d)
}
chart_humidity <- function(narrow = FALSE) {
  d <- pick(TAB$humidity_sensors, site = c("London", "Manchester")); d <- d[order(d$site), ]; r <- rows_of(d$change_made); d$y <- r[d$change_made] + ifelse(d$site == "London", .13, -.13); d$x <- d$change; d$tip <- tip_html(d$site, Change = paste(signed(d$change, 2), UNIT), `95% interval` = paste(num(d$lo, 2), "to", num(d$hi, 2)))
  p <- ggplot(d, aes(x, y, colour = site, shape = site)) + geom_vline(xintercept = 0, colour = INK2, linewidth = .6) + geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = .9) + geom_point(size = DOT) + scale_colour_manual(values = c(London = BLUE, Manchester = ORANGE)) + scale_shape_manual(values = c(London = 16, Manchester = 15)) +
    scale_x_continuous(breaks = if (narrow) c(-.4, -.2, 0) else waiver(), labels = function(v) paste0(ifelse(v > 0, "+", ""), minus_axis(v))) + scale_y_continuous(breaks = unname(r), labels = vapply(names(r), function(s) paste(strwrap(s, if (narrow) 19 else 30), collapse = "\n"), ""), limits = c(.45, max(r) + .55), expand = c(0, 0)) + labs(x = if (narrow) paste0("Change (", UNIT, ")") else paste0("Change in average error (", UNIT, ")"), y = NULL) + look() + legend_rows(narrow)
  list(plot = p, points = d)
}
