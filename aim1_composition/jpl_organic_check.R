# jpl_organic_check.R
# Do the two JPL composition results depend on the reported organic mass? OM is below OC on many of these filters, which cannot be right for both.
# Three versions of JPL organic mass: reported OM, OC x 1.4, OC x 1.8. Sulfate, nitrate, the denominator (organics + sulfate + nitrate), models and validation are as in the paper.
#   Local: fitted at JPL, whole months held out. Transferred: fitted at the five ASCENT stations, applied to JPL. M1 = RH and temperature; M3 = plus sulfate and nitrate fractions.
# Set up before the result was seen, 2026-12-23. Input jpl_oc.csv: SPARTAN USPA v3.1.4, FT-IR OC and OM by filter start date. Writes output/jpl_organic_* only (the sourced step also rewrites its own outputs, unchanged).
# Rule fixed before any result: the contrast holds if, for both ratios, the 95% interval for the change in MAE from adding composition is entirely above zero locally and entirely below zero when transferred.
# The test assumes that OC is right and OM is wrong, which only SPARTAN can confirm. Approved on 2026-12-23.
HERE0 <- "./aim1_composition"
invisible(capture.output(source(file.path(HERE0,"composition_transfer.R")))); options(width=200)
source(file.path(HERE0,"held_out_months.R"))
oc <- fread(file.path(HERE0,"jpl_oc.csv"))[,day:=as.integer(as.Date(t0))]; jj <- fread(file.path(HERE,"jpl_purpleair_filter_composition_days.csv"))[,day:=as.integer(as.Date(t0))]
K <- merge(merge(J,jj[,.(day,tot0=tot)],by="day"),oc[,.(day,OM,OC)],by="day"); stopifnot(nrow(K)==145,!anyNA(K$OC),all(K$OC>0),max(abs(K$org*K$tot0-pmax(K$OM,0)))<.01)
cat("Filters:",nrow(K)," without organic carbon: 0   OM below OC:",sum(K$OM<K$OC),"\n")
VS <- list(`Reported OM`=K$org,`OC x 1.4`=1.4*K$OC/K$tot0,`OC x 1.8`=1.8*K$OC/K$tot0); fs <- list(M1=F[[BASE]],M3=F[[CORE]]); out <- list(); frac <- list(); PP <- list()
for(v in names(VS)) { D <- copy(K)[,org:=VS[[v]]][,nr:=org+so4+no3][,`:=`(s_so4=so4/nr,s_no3=no3/nr)]
  frac[[v]] <- D[,.(version=v,sulfate=round(median(s_so4),3),nitrate=round(median(s_no3),3),nitrate_p95=round(quantile(s_no3,.95),3),r_sulfate=round(cor(s_so4,K$s_so4),2),r_nitrate=round(cor(s_no3,K$s_no3),2),sum_over_mass=round(median(nr*tot0/ref),2))]
  L <- lomo(D,fs); T <- copy(D); for(k in names(fs)) T[,(k):=fitp(fs[[k]],main,T)]
  for(w in c("Local","Transferred")) { P <- if(w=="Local") L else T; set.seed(1); g <- gain(P,"M1","M3","JPL")[1]; PP[[paste(w,v)]] <- P; out[[length(out)+1]] <- data.table(calibration=w,version=v,n=nrow(P),M1=mean(abs(P$M1-P$ref)),M3=mean(abs(P$M3-P$ref)),bias_M1=mean(P$M1-P$ref),bias_M3=mean(P$M3-P$ref),cut=g$cut,lo=g$lo,hi=g$hi) } }
R <- rbindlist(out)[order(calibration)]; stopifnot(abs(R[calibration=="Local"&version=="Reported OM",c(M1,M3)]-c(1.35,.98))<.0051,abs(R[calibration=="Transferred"&version=="Reported OM",c(M1,M3)]-c(1.83,2.39))<.0051)
fwrite(R,O("jpl_organic_scores.csv")); fwrite(rbindlist(frac),O("jpl_organic_fractions.csv")); cat("\nFractions by version\n"); print(rbindlist(frac)); cat("\nMAE, ug/m3; cut = M1 minus M3 (positive = composition helps), 95% interval, whole weeks resampled, fitted models held fixed\n"); print(R[,lapply(.SD,function(x) if(is.numeric(x)) round(x,3) else x)])
cat("\nM3 error with estimated organics minus M3 error with reported OM, same filters, 95% interval\n"); for(w in c("Local","Transferred")) for(v in names(VS)[2:3]) { a <- PP[[paste(w,v)]]; b <- PP[[paste(w,"Reported OM")]]; a <- copy(a)[,M3r:=b$M3]; set.seed(1); g <- gain(a,"M3","M3r","JPL")[1]; cat(sprintf("%-12s %-9s %+.3f (%+.3f, %+.3f)\n",w,v,g$cut,g$lo,g$hi)) }
cat("DONE\n")
