# Is "no attenuation" the best response, or only the edge of the range tried?
# The response below 0.30 um is multiplied by (0.30/D)^beta. beta = 0 is the response without attenuation (alpha = 0);
# beta > 0 gives particles below 0.30 um more weight than any published form of the response. "fig5" is the Figure 5 reading.
# Run from this folder: Rscript manchester_small_particle_weight.R   (needs data.table; reads the hourly tables)
# Writes manchester_small_particle_weight.csv
suppressMessages(library(data.table)); setDTthreads(2)
e <- new.env(); sys.source("manchester_shared_main.R", envir = e)   # loaders, Mie, response, lomo()
air <- e$air; F1 <- e$F1; S1 <- e$S1; qsca <- e$qsca; Sf <- e$Sf; Pf <- e$Pf; lomo <- e$lomo
met <- c("rh", "rh2", "temp"); rm <- function(z) sqrt(mean(z^2))
per <- function(d) fifelse(d <= as.IDate("2020-08-31"), "to 31 Aug 2020", fifelse(d <= as.IDate("2021-08-23"), "1 Sep 2020 to 23 Aug 2021", "from 24 Aug 2021"))
beta <- c(0, 0.5, 1, 2, 3, 4, 6); bn <- paste0("b", beta)
resp <- c(list(fig5 = function(d) Sf(d) * Pf(d)), setNames(lapply(beta, function(b) function(d) Sf(d) * ifelse(d < .3, (.3 / d)^b, 1)), bn))
sc <- grep("^d[0-9]", names(S1), value = TRUE); Ds <- as.numeric(sub("d", "", sc)) / 1000; XS <- as.matrix(S1[, ..sc]) / 64
fc <- grep("^d[0-9]", names(F1), value = TRUE); Df <- as.numeric(sub("d", "", fc)); XF <- as.matrix(F1[, ..fc])
sig <- function(D, Tf) qsca(D) * pi / 4 * D^2 * Tf(D); vol <- function(D) pi / 6 * D^3
build <- function(X, D, keep, vkeep) { o <- data.table(V05 = as.vector(X[, vkeep, drop = FALSE] %*% vol(D[vkeep]))); for (r in names(resp)) o[[r]] <- as.vector(X[, keep, drop = FALSE] %*% sig(D[keep], resp[[r]])); o }
Fd <- cbind(time = F1$time, build(XF, Df, Df < 2.5, Df < .5))[F1$n >= 45]                                   # FIDAS as reported, to 2.5 um
Sa <- cbind(time = S1$time, build(XS, Ds, Ds >= .0166 & Ds <= .604, Ds >= .0166 & Ds < .5))[S1$n >= 9]     # SMPS alone
Js <- cbind(time = S1$time, build(XS, Ds, Ds < .453, Ds < .453))[S1$n >= 9]; Jf <- cbind(time = F1$time, build(XF, Df, Df >= .453 & Df < 2.5, Df >= .453 & Df < .5))[F1$n >= 45]
J <- merge(Js, Jf, by = "time", suffixes = c("", ".f")); for (v in c("V05", names(resp))) J[[v]] <- J[[v]] + J[[paste0(v, ".f")]]; J <- J[, c("time", "V05", names(resp)), with = FALSE]
daily <- function(P) { h <- merge(air[, .(time, pa = pa_med, ref, rh, temp)], P, by = "time"); h <- h[complete.cases(h)]; h[, day := as.IDate(time)]
  d <- h[, c(.(nh = .N), lapply(.SD, mean)), by = day, .SDcols = setdiff(names(h), c("time", "day"))][nh >= 18]
  d[, `:=`(mon = format(day, "%Y-%m"), wk = as.integer(floor((as.integer(day) - 4) / 7)), rh2 = rh^2)]; setorder(d, day); d[] }
score <- function(d, lab) { y <- log(d$pa); r2 <- function(z) 1 - sum(z^2) / sum((y - mean(y))^2); vs <- c("V05", names(resp))
  E <- sapply(vs, function(v) { x <- copy(d); x[, q := log(get(v))]; lomo(x, y, c("q", met)) })
  # beta chosen inside each training set, then scored on the month left out
  X <- lapply(bn, function(v) as.matrix(cbind(1, log(d[[v]]), d[, ..met]))); names(X) <- bn; es <- numeric(nrow(d)); ch <- c()
  for (m in unique(d$mon)) { i <- d$mon == m; ins <- sapply(bn, function(v) { b <- qr.coef(qr(X[[v]][!i, , drop = FALSE]), y[!i]); mean((y[!i] - X[[v]][!i, , drop = FALSE] %*% b)^2) }); v <- bn[which.min(ins)]; ch <- c(ch, v); es[i] <- E[i, v] }
  set.seed(1); g <- split(seq_len(nrow(d)), d$wk); w <- lapply(1:2000, function(b) unlist(g[sample.int(length(g), replace = TRUE)], use.names = FALSE))
  bt <- vapply(w, function(j) rm(es[j]) - rm(E[j, "b0"]), 0)
  cbind(data.table(sizes = lab, days = nrow(d), months = uniqueN(d$mon)), as.data.table(t(setNames(apply(E, 2, r2), paste0("R2_", vs)))),
        data.table(R2_selected = r2(es), most_chosen = names(which.max(table(ch))), months_choosing_b0 = sum(ch == "b0"), rmse_selected_minus_b0 = rm(es) - rm(E[, "b0"]), lo = quantile(bt, .025), hi = quantile(bt, .975))) }
dF <- daily(Fd); dS <- daily(Sa); dJ <- daily(J)
res <- rbind(score(dF, "FIDAS as reported, to 2.5 um"), rbindlist(lapply(unique(per(dS$day)), function(p) score(dS[per(day) == p], paste("SMPS alone,", p)))),
             rbindlist(lapply(unique(per(dJ$day)), function(p) score(dJ[per(day) == p], paste("SMPS + FIDAS,", p)))))
options(width = 250); print(res[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)]); fwrite(res, "manchester_small_particle_weight.csv")
