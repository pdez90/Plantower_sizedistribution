# 2_compare.R: recalculate Figure 5 of Ouimette et al. (2024) under its own conditions and compare.
library(data.table); source("pms5003_response.R"); tr <- fread("output/traced_curves.csv")
stopifnot(abs(mie(10*LAMBDA_UM/pi, 1.5+0i, 0)$q - 2.882) < .001)              # published Mie test value
Q <- function(D, m) sapply(D, function(d) mie(d, m, 0)$q)
ideal <- function(D, rho, m = 1.51+0i) 1.5*Q(D, m)/(rho*D)                      # Equation 13, m2/g
ours <- function(D) eff_table1(D)*det_fig5(D)
at <- function(cv, D, v = "y") { t <- tr[curve == cv]; approx(log(t$D), t[[v]], log(D))$y }

cat("\n1. Ideal curve: which density was plotted? (traced / Mie, median and 5-95%)\n")
q <- function(x) sprintf("%.3f (%.3f-%.3f)", median(x), quantile(x,.05), quantile(x,.95))
for (r in list(c("Figure 5, ideal",1.51,1.70), c("Figure 5, ideal",1.51,1.77), c("Figure S53, RH 21%",1.51,1.77), c("Figure S53, RH 89%",1.36,1.15), c("Figure S53, RH 89%",1.36,1.24))) {
  t <- tr[curve == r[1] & D > .15 & D < 10][seq(1, .N, 3)]
  cat(sprintf("%-20s index %s density %s: %s\n", r[1], r[2], r[3], q(t$y/ideal(t$D, as.numeric(r[3]), as.numeric(r[2])+0i)))) }

# 2. Response factor T = PMS5003 curve / Mie ideal curve. Density 1.77 (dry) and 1.24 (wet, main text) follow from step 1
#    and from the agreement of the two S54 curves
tr[curve == "Figure 5, PMS5003",  T := y/ideal(D, 1.77)]
tr[curve == "Figure S54, RH 21%", T := y/ideal(D, 1.77)]
tr[curve == "Figure S54, RH 89%", T := y/ideal(D, 1.24, 1.36+0i)]
fwrite(tr[!is.na(T)], "output/response_factor_traced.csv")
W <- c(.20,.21,.22,.23,.24,.25,.26,.27,.28,.29,.30,.32,.35,.40,.50,.60,.70,.90,1,1.5,2)
tab <- data.table(D = W, S54_dry = at("Figure S54, RH 21%",W,"T"), S54_wet = at("Figure S54, RH 89%",W,"T"),
  Fig5 = at("Figure 5, PMS5003",W,"T"), ours = ours(W), table1 = eff_table1(W), eq16 = eff_eq16(W))
cat("\n2. Response factor by diameter\n"); print(tab, digits = 2, nrows = 50); fwrite(tab, "output/response_factor_table.csv")
g <- exp(seq(log(.215), log(2), length.out = 300)); s <- at("Figure S54, RH 21%",g,"T")
cat("RMS difference between readings: S54 wet - dry", signif(sqrt(mean((at("Figure S54, RH 89%",g,"T")-s)^2, na.rm=TRUE)),2),
    "; Figure 5 dashes - S54 dry", signif(sqrt(mean((at("Figure 5, PMS5003",g,"T")-s)^2, na.rm=TRUE)),2), "\n")
dif <- function(f, lo, hi) { u <- g >= lo & g <= hi; c(rms = sqrt(mean((f(g[u])-s[u])^2)), max = max(abs(f(g[u])-s[u])), rel_rms = sqrt(mean((f(g[u])/s[u]-1)^2))) }
cat("Difference from S54 (absolute RMS, absolute maximum, relative RMS)\n")
print(rbind("ours 0.22-0.30" = dif(ours,.22,.30), "ours 0.30-1.0 (Table 1)" = dif(ours,.30,1), "ours 1.0-2.0 (Table 1)" = dif(ours,1,2),
  "Eq 16 0.30-1.0" = dif(eff_eq16,.30,1), "Eq 16 1.0-2.0" = dif(eff_eq16,1,2)), digits = 2)

cat("\n3. Curves under Figure 5 conditions (1.51+0i, 1.77 g/cm3), PMS5003 MSE in m2/g\n")
D <- c(.22,.25,.28,.30,.35,.40,.50,.60,.70,1,1.5,2)
m <- data.table(D, ideal_traced = at("Figure 5, ideal",D), ideal_calc = ideal(D,1.77), pms_S54 = at("Figure S54, RH 21%",D), pms_calc = ideal(D,1.77)*ours(D), pms_eq16 = ideal(D,1.77)*eff_eq16(D))
print(m, digits = 3); fwrite(m, "output/mse_table.csv")
pk <- function(x,y) x[which.max(y)]; gg <- exp(seq(log(.2),log(1),length.out=2000)); cat("Peak diameter: S54", round(pk(gg, at("Figure S54, RH 21%",gg)),3), " ours", round(pk(gg, ideal(gg,1.77)*ours(gg)),3), "\n")
cat("Values printed in the paper: T(0.79) =", round(1.10/4.42,3), " T(1.18) =", round(.45/4.46,3), "| traced:", round(at("Figure S54, RH 21%",c(.79,1.18),"T"),3), "| ours:", round(ours(c(.79,1.18)),3), "\n")

cat("\n4. Which function describes the published response? Fit to the S54 dry curve, 0.205-2.2 um\n")
S <- function(D, k, c0) c0 + (1-c0)*exp(-k*pmax(D-.3, 0))
F <- list("logistic in ln D" = function(D,p) S(D,p[3],p[4])/(1+(D/p[1])^(-p[2])), "logistic in D" = function(D,p) S(D,p[3],p[4])/(1+exp(-(D-p[1])*p[2])),
          "normal in ln D" = function(D,p) S(D,p[3],p[4])*pnorm(log(D/p[1])*p[2]))
P0 <- list(c(.25,20,3,.04), c(.25,85,3,.04), c(.25,13,3,.04)); fits <- list()
for (cv in c("Figure S54, RH 21%","Figure S54, RH 89%")) { d <- tr[curve == cv & D >= .205 & D <= 2.2]
  for (i in 1:3) { o <- optim(P0[[i]], function(p) sum((d$T - F[[i]](d$D,p))^2), control = list(maxit = 5000, parscale = P0[[i]], reltol = 1e-12))
    fits[[paste(cv, names(F)[i])]] <- o$par; cat(sprintf("%s, %-17s D50 %.4f  steepness %.1f  decay %.3f /um  floor %.4f  RMS %.4f\n", cv, names(F)[i], o$par[1], o$par[2], o$par[3], o$par[4], sqrt(o$value/nrow(d)))) } }
p <- fits[["Figure S54, RH 21% logistic in ln D"]]; fwrite(data.table(D50=p[1],k=p[2],decay=p[3],floor=p[4]), "output/fitted_response.csv")
cat("Fitted attenuation at 0.20, 0.25, 0.30 um:", round(1/(1+(c(.2,.25,.3)/p[1])^(-p[2])),3), "| caption of Figure 7: 0.01 at 0.20, 0.50 at 0.30\n")

cat("\n5. Does the geometry in Section S2.5 produce the decline below 0.30 um? (our rebuild, 1.52+0.002i, 50% criterion)\n")
b <- pms_model(); x <- c(.2,.25,.28,.29,.299,.301,.4,.7,1,2,10); print(data.table(D=x, rebuilt=round(b$sized_fraction(x),3), table1=c(rep(NA,6),.724,.340,.135,.047,.010), peak_power_W=signif(b$peak_power(x),3)))
