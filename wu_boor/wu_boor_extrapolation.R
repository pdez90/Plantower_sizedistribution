# Can lognormal fits to sizes below 0.81 um recover the volume above it? Test on Wu and Boor (2021).
# Run in this folder after wu_boor_response.R:   Rscript wu_boor_extrapolation.R
suppressMessages({library(data.table); library(ggplot2); library(parallel)}); options(width = 200); RNGkind("L'Ecuyer-CMRG"); set.seed(5)
source("lognormal_extrapolate.R"); find <- function(f) f[file.exists(f)][1]; NC <- 6; CUT <- .81; B <- 4000
source(find(c("../R_analysis/pms5003_response.R", "../jpl-size-bias/pms5003_response.R"))); amb <- pms_model(D = exp(seq(log(.05), log(12), length.out = 300)))
resp <- function(d) amb$scattering(d) * eff_table1(d) * det_fig5(d)
u <- fread("wu_boor_measures.csv"); modes <- fread("wu_boor_modes.csv"); modes[sigma == 219, sigma := 2.19]
dens <- function(i, q, d) { m <- modes[id == i & quantity == q]; o <- numeric(length(d)); for (k in seq_len(nrow(m))) o <- o + m$amount[k] * .lnm(d * 1000, m$d_nm[k], m$sigma[k]); o }
vol <- function(r, d) { if (r$table == 6) return(dens(r$id, "V", d)); v <- if (r$table == 4) dens(r$id, "V", d) else dens(r$id, "M", d) / 1.65
  if (!is.na(r$lo1) && r$lo2 > 100) { s <- d < r$lo2 / 1000; v[s] <- (dens(r$id, "N", d) * pi / 6 * d^3)[s] }; v }
grid <- function(lo, hi, per_decade = 32) { e <- exp(seq(log(lo), log(hi), length.out = max(2, round(per_decade * log10(hi / lo))) + 1)); k <- length(e); list(D = sqrt(e[-1] * e[-k]), h = log(e[2] / e[1]), lo = e[-k], hi = e[-1]) }
counts <- function(v, q, on = TRUE) (v * q$h / (pi / 6 * .cube(q$lo[on], q$hi[on])))       # dV/dlnD to particles per bin

# ---- 1. The exploratory check in the lead author's notes: Table S6 mass fits, one mode ---------
s6 <- fread("wu_boor_rows.csv")[table == 6 & lo1 <= 56 & hi1 >= 2500]
explore <- function(ids, lo) rbindlist(lapply(ids, function(i) { g <- grid(.056, .82, 64); t <- grid(.82, 2.5, 400)
  v <- dens(i, "M", g$D); a <- sum(dens(i, "M", t$D)) * t$h; x <- extend_dist(counts(v, g), g$lo, g$hi, "B1", from = lo, cut = .82)
  data.table(id = i, true = a / (a + sum(v) * g$h), est = x$missing, r2 = x$r2, est_units = x$Vext * log(10) / (x$Vext * log(10) + x$Vobs), est_units15 = x$Vext * log(10) / (x$Vext * log(10) + sum(v[g$D >= .15]) * g$h)) }))
sm <- function(z, lab) z[, .(set = lab, n = .N, median_true = median(true), median_est = median(est), median_est_if_log10_mixed = median(est_units), error_if_mixed = median(abs(est_units - true)), median_abs_error = median(abs(est - true)), good_fits = sum(r2 > .95), good_fits_off_by_10 = sum(r2 > .95 & abs(est - true) > .1))]
e1 <- explore(s6$id, .15); e2 <- explore(s6$id, .25); wide <- modes[quantity == "M", .(ok = all(sigma < 4 & d_nm < 20000 & d_nm > 10)), by = id][ok == TRUE, id]
ex <- rbind(sm(e1, "all S6 from 0.056 um, fit from 0.15"), sm(e1[id %in% wide], "same, without modes of extreme width or size"), sm(e1[id %in% u[use == "used", id]], "same, in my 109"), sm(e2, "all, fit from 0.25"))
cat("\n1. Exploratory check repeated (Table S6 mass, cut 0.82 um)\n"); print(ex); fwrite(ex, "extrapolation_exploratory_check.csv")
cat("Named examples, percent above 0.82 um\n"); print(merge(e1, s6[, .(id, city, reference)], by = "id")[city %in% c("Pittsburgh", "Fresno", "Newark", "Prague", "Helsinki"), .(city, reference, true = round(100 * true, 1), est = round(100 * est, 1), est_if_log10_mixed = round(100 * est_units, 1), and_from_0.15 = round(100 * est_units15, 1), r2 = round(r2, 3))])

# ---- 2. Held-out cities, 109 volume distributions -----------------------------------------
u <- u[use == "used"]; g <- grid(.056, CUT); t <- grid(CUT, 2.5, 400)
truth <- rbindlist(lapply(seq_len(nrow(u)), function(j) { r <- u[j]; on <- g$D >= r$lo / 1000; v <- vol(r, g$D); a <- vol(r, t$D); Vo <- sum(v[on]) * g$h; Va <- sum(a) * t$h
  data.table(id = r$id, city = r$city, region = r$region, table = r$table, miss = Va / (Va + Vo), above1 = sum(a[t$D >= 1]) * t$h / (Va + Vo),
    full = (sum((v * resp(g$D))[on]) * g$h + sum(a * resp(t$D)) * t$h) / (Va + Vo), cut = sum((v * resp(g$D))[on]) * g$h / Vo) }))
par <- CJ(sigma_max = c(1.5, 1.7, 2, 2.5), k = c(0, .1, .2, .35, .5, .75), Dc = c(2, 3.5))[!(k == 0 & Dc == 3.5)]
ST <- list()   # starting grids, shared by all rows because the fitted bins are the same
for (fr in c(.15, .25)) { q <- grid(.056, CUT); o <- q$D >= fr; for (sg in unique(par$sigma_max)) ST[[paste(fr, "C", sg)]] <- .starts(q$lo[o], q$hi[o], 1, sg, c(.05, 2), 1.15)
  for (n in 1:2) ST[[paste0(fr, " B", n)]] <- .starts(q$lo[o], q$hi[o], n, 4, c(.05, 2), 1.15) }
run <- function(j, from = .15, noise = 0, what = c("B1", "B2", "C"), ps = seq_len(nrow(par))) { r <- u[j]; q <- grid(.056, CUT); on <- q$D >= r$lo / 1000; v <- vol(r, q$D[on])
  if (noise > 0) v <- v * exp(rnorm(length(v), 0, noise)); N <- counts(v, q, on); lo <- q$lo[on]; hi <- q$hi[on]
  one <- function(m, p = 0L) { x <- extend_dist(N, lo, hi, m, from = from, prior = if (p) list(sigma_max = par$sigma_max[p], k = par$k[p], Dc = par$Dc[p], sigma_c = 2) else WB_PRIOR, S = ST[[if (p) paste(from, "C", par$sigma_max[p]) else paste(from, m)]])
    data.table(id = r$id, method = m, p = p, miss = x$missing, full = response_full(x, N, lo, hi, resp), r2 = x$r2, ok = x$ok, tail = sum((v * q$h)[q$D[on] >= .6]) / x$Vobs) }
  rbindlist(c(lapply(setdiff(what, "C"), one), if ("C" %in% what) lapply(ps, function(p) one("C", p)))) }
all_runs <- function(...) rbindlist(mclapply(seq_len(nrow(u)), run, ..., mc.cores = NC))
wt <- function(city) 1 / as.numeric(table(city)[city])                     # each city counts once
wmed <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
lgt <- function(p) qlogis(pmin(pmax(p, .001), .999))
held_out <- function(P, keep = truth$id) { tr <- truth[id %in% keep]; P <- merge(P[id %in% keep], tr[, .(id, city, t_miss = miss)], by = "id")
  B1 <- merge(P[method == "B1", .(id, est = miss, tail)], tr, by = "id"); C <- P[method == "C"]; out <- list(); chosen <- list()
  for (ct in unique(tr$city)) { te <- B1[city == ct]; tn <- B1[city != ct]; w <- wt(tn$city)
    ra <- wmed((tn$full - tn$cut * (1 - tn$miss)) / tn$miss, w); rf <- function(m, cut) cut * (1 - m) + ra * m       # typical response of the unseen sizes
    med <- wmed(tn$miss, w); kt <- wmed(tn$miss / (1 - tn$miss) / tn$tail, w); mt <- kt * te$tail / (1 + kt * te$tail)
    f <- lm(lgt(miss) ~ lgt(est), tn, weights = w); mb <- plogis(predict(f, te))
    best <- if (nrow(C)) { sc <- C[city != ct, .(e = weighted.mean(abs(miss - t_miss), wt(city))), by = p]; sc[which.min(e), p] } else -1L
    out[[ct]] <- rbind(te[, .(id, method = "A", miss = 0, full = cut)], te[, .(id, method = "Typical value", miss = med, full = rf(med, cut))], te[, .(id, method = "Last bins scaled", miss = mt, full = rf(mt, cut))],
      P[city == ct & method %in% c("B1", "B2"), .(id, method, miss, full)], C[city == ct & p == best, .(id, method, miss, full)], te[, .(id, method = "B1 recalibrated", miss = mb, full = rf(mb, cut))])
    chosen[[ct]] <- best }
  list(p = merge(rbindlist(out), tr[, .(id, city, table, t_miss = miss, t_full = full)], by = "id"), chosen = unlist(chosen)) }
score <- function(p, lab) { s <- p[, .(err = mean(abs(miss - t_miss)), bias = mean(miss - t_miss), rerr = mean(abs(log(full / t_full)))), by = .(method, city)]
  bm <- s[method == "Typical value"][order(city)]; rbindlist(lapply(unique(s$method), function(m) { x <- s[method == m][order(city)]; d <- 100 * (x$err - bm$err); q <- quantile(replicate(B, mean(sample(d, replace = TRUE))), c(.025, .975))
    pr <- p[method == m]; w <- wt(pr$city); data.table(set = lab, method = m, cities = nrow(x), median_error = 100 * median(x$err), mean_error = 100 * mean(x$err), bias = 100 * mean(x$bias), minus_typical = mean(d), lo = q[[1]], hi = q[[2]],
      off_by_10 = 100 * weighted.mean(abs(pr$miss - pr$t_miss) > .1, w), corr = if (sd(pr$miss) > 1e-9) cov.wt(cbind(pr$miss, pr$t_miss), w / sum(w), cor = TRUE)$cor[1, 2] else NA_real_, response_error_pct = 100 * mean(x$rerr)) })) }
P <- all_runs(); H <- held_out(P); S <- score(H$p, "109 distributions, fit from 0.15 um")
cat("\n2. Whole cities held out. Errors in percentage points of volume; one score per city\n"); print(S)
cat("Settings chosen for C, number of held-out cities:\n"); print(par[, p := .I][as.data.table(table(p = H$chosen))[, p := as.integer(p)], on = "p"])
P25 <- all_runs(from = .25); S2 <- score(held_out(P25)$p, "fit from 0.25 um"); print(S2)
fit <- merge(P[method %in% c("B1", "B2")], truth[, .(id, city, t = miss)], by = "id")
gf <- fit[, .(fits = .N, r2_above_.95 = sum(r2 > .95), of_those_off_by_10 = sum(r2 > .95 & abs(miss - t) > .1), r2_above_.99 = sum(r2 > .99), of_those_off_by_10b = sum(r2 > .99 & abs(miss - t) > .1), flagged = sum(!ok)), by = method]
cat("\nDoes a good fit below the cut mean a good extrapolation?\n"); print(gf)
fwrite(rbind(S, S2), "extrapolation_scores.csv"); fwrite(H$p, "extrapolation_predictions.csv"); fwrite(gf, "extrapolation_good_fits.csv")

# Final settings for approach C, chosen on all 109 (these go into WB_PRIOR)
al <- merge(P[method == "C"], truth[, .(id, city, t = miss)], by = "id")[, .(error = 100 * weighted.mean(abs(miss - t), wt(city))), by = p][order(error)]
cat("\nBest settings for C on all cities\n"); print(cbind(par[al$p[1:5]], al[1:5, .(error)])); fwrite(cbind(par[al$p], al[, .(error)]), "extrapolation_C_settings.csv")

# ---- 3. How easy is this test? ------------------------------------------------------------
# (a) Function check: a distribution that really is one mode must be recovered. (b) Noise in each bin. (c) Rows whose sizes above
# and below the cut came from different instruments and separate fits, against impactor rows where one set of modes covers both.
q <- grid(.056, CUT); x <- extend_dist(counts(.lnm(q$D, .4, 2), q), q$lo, q$hi, "B1"); tt <- pnorm((log(c(.056, .81, 2.5)) - log(.4)) / log(2)); cat("\nFunction check, one true mode: missing", round(x$missing, 4), "true", round((tt[3] - tt[2]) / (tt[3] - tt[1]), 4), "\n")
pc <- al$p[1]; nz <- rbindlist(lapply(c(0, .05, .1, .2), function(s) { z <- rbindlist(lapply(1:(if (s > 0) 5 else 1), function(rep) { set.seed(100 + rep); all_runs(noise = s, ps = pc) }))
  z <- merge(z, truth[, .(id, city, t = miss)], by = "id"); z[, .(noise = s, mean_error = 100 * weighted.mean(abs(miss - t), wt(city)), flagged = 100 * mean(!ok)), by = method] }))
cat("\nNoise in each of 32 bins per decade (C at its final settings, not held out)\n"); print(dcast(nz, method ~ noise, value.var = "mean_error")); fwrite(nz, "extrapolation_noise.csv")
two <- u[table != 6 & !is.na(lo1) & lo2 >= 600 & lo2 <= 1000, id]; cmp <- H$p[, .(id, method, city, e = 100 * (miss - t_miss), src = fifelse(id %in% two, "separate fits meet at 0.6 to 1 um", fifelse(table == 6, "impactor, one set of modes", "other")))]
cm <- cmp[method %in% c("Typical value", "B1", "B2", "C"), .(rows = .N, cities = uniqueN(city), mean_error = weighted.mean(abs(e), wt(city)), bias = weighted.mean(e, wt(city))), by = .(src, method)]
cat("\nBy how the sizes above the cut were measured\n"); print(cm[order(src)]); fwrite(cm, "extrapolation_by_source.csv")

# ---- Figure -------------------------------------------------------------------------------
lb <- c(`Typical value` = "Typical value for other cities", B1 = "B: one mode extended", B2 = "B: two modes extended", C = "C: assumed coarse mode added")
fd <- H$p[method %in% names(lb), .(miss = 100 * mean(miss), t = 100 * mean(t_miss)), by = .(method, city)]; fd[, lab := sprintf("%s\nmean error %.1f points", lb[method], S$mean_error[match(method, S$method)])]; fd[, lab := factor(lab, unique(lab)[order(match(unique(method), names(lb)))])]
f <- ggplot(fd, aes(t, miss)) + geom_abline(linetype = "22", colour = "#777777") + geom_point(colour = "#1f4e79", size = 1.4) + facet_wrap(~lab, nrow = 2) + coord_equal(xlim = c(0, 70), ylim = c(0, 70)) +
  labs(x = "Published volume above 0.81 \u00b5m (%)", y = "Predicted from smaller sizes (%)") + theme_classic(9) + theme(strip.background = element_blank(), axis.text = element_text(size = 8, colour = "black"), strip.text = element_text(size = 8.5))
ggsave("extrapolation_test.png", f, width = 5, height = 5.4, dpi = 300, bg = "white")
cat("\nDONE\n")
