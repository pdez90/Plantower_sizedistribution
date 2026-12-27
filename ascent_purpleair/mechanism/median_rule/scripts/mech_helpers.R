# mech_helpers.R: shared by the mechanism scripts. The response curve is one swappable function: S(D, version)
suppressPackageStartupMessages({library(data.table); library(parallel)}); options(width=210); setDTthreads(1)
OUT <- "./ascent_purpleair"; source(file.path(OUT,"scripts/size_helpers.R")); MR <- Sys.getenv("MR_OUT","mechanism/median_rule/output"); MO <- function(f) file.path(OUT,MR,f)   # MR_OUT and SCAN_ZETA are set only for section P
NC <- 8; RNGkind("L'Ecuyer-CMRG"); set.seed(1); SITES <- c("Rubidoux","LookRock","SouthDeKalb","LaCasa")
vol1 <- function(D) pi/6*D^3
cs <- function(D,m=REF_INDEX) vapply(D,function(d) q_sca(pi*d/LAMBDA,m)*pi/4*d^2,0)
# Table 1 sizing efficiency (50% of peak power), straight lines in log-log between the published points; 1 at and below 0.30 um
eff_table1 <- function(D) exp(approx(log(c(.01,.30,.40,.70,1,2,10)),log(c(1,1,.724,.340,.135,.047,.010)),log(D),rule=2)$y)
# Roll-off below 0.30 um read off Figure 5 (PMS5003 / ideal line). Checked by digitising the figure: 02b_digitise_figure5.R
det_fig5 <- function(D) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),D,yleft=0,yright=1)$y
det_fig7 <- detect_eff
VER <- c(V1="Eq. 16, no roll-off",V2="Eq. 16, Figure 5 roll-off",V3="Table 1, Figure 5 roll-off",V4="Eq. 16, Figure 7 detection limit")
RF <- function(D,v) switch(v,V1=sizing_eff(D),V2=sizing_eff(D)*det_fig5(D),V3=eff_table1(D)*det_fig5(D),V4=sizing_eff(D)*det_fig7(D))
S <- function(D,version,m=REF_INDEX) cs(D,m)*RF(D,version)/vol1(D)   # um^-1, per unit particle volume
B <- readRDS(MO("hourly_bins.rds")); um <- B$um; if(nzchar(Sys.getenv("SCAN_ZETA"))) { source(file.path(OUT,"mechanism/median_rule/scripts/scan_diameter.R")); um <- scan_true(um,as.numeric(Sys.getenv("SCAN_ZETA"))) }; h <- B$h; VOL <- sweep(B$N,2,vol1(um),`*`); BIN <- c(.10,.20,.30,.40,.50,.60,.81)
binsum <- function(V,br) sapply(seq_len(length(br)-1),function(j) rowSums(V[,um>=br[j]&um<br[j+1],drop=FALSE]))
key <- paste(h$site,h$day); nh <- table(key); keep <- key%in%names(nh)[nh>=18]
dkey <- key[keep]; u <- unique(dkey); DV <- rowsum(VOL[keep,],dkey,reorder=FALSE)/as.vector(nh[u])       # daily mean volume in each native bin
D <- h[keep,.(n=.N,pa=mean(pa),ref=mean(ref),rh=mean(rh)),by=.(site,day,week)][,ratio:=pa/ref]; stopifnot(identical(paste(D$site,D$day),rownames(DV)))
q95 <- function(x) quantile(x,c(.025,.975),na.rm=TRUE,names=FALSE); rnd <- function(d,k=2) as.data.table(lapply(d,function(v) if(is.numeric(v)) round(v,k) else v))
