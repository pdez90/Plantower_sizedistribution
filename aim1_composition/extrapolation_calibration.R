# extrapolation_calibration.R
# Do sizes extrapolated above 0.81 um improve PurpleAir calibration in months or sites left out?
# Run: Rscript extrapolation_calibration.R 2>&1 | tee extrapolation_calibration_log.txt     Writes output/ex_* only.
# Input: extrapolated_predictors.csv, one row per site and hour: site, hour (UTC), observed, one column per version, optional share_<version>. Names ending in _failed did not pass validation.
#
# Choices fixed before the file was seen
#  - Same days, months, sites, weather, sensors and scores as the size and composition comparison. Hours are averaged to days (18 or more), then logged.
#  - Changed before any result was seen, because the one-mode and two-mode fits (B1, B2) fail on many days: C is compared with observed and constant on every
#    day it covers; B1 and B2 are each compared with observed and constant on the days where that version exists.
#  - 'constant' adds the same typical share every day, so it carries no daily information. A gain counts only if it also beats 'constant'.
#  - Primary: cut in calibration MAE against the observed sizes, mean of three sites, held-out months. "Improves" needs a refitted 95% interval above zero.
source("./aim1_composition/calib_harness.R")
f <- file.path(ROOT,"ascent_purpleair/mechanism/output/extrapolated_predictors.csv"); stopifnot(file.exists(f)); cat("Input:",f,"\n",format(file.info(f)$mtime),file.info(f)$size,"bytes\n")
x <- fread(f); if(!inherits(x$hour,"POSIXct")) x[,hour:=as.POSIXct(hour,tz="UTC",tryFormats=c("%Y-%m-%dT%H:%M:%SZ","%Y-%m-%d %H:%M:%S","%Y-%m-%d %H:%M"))]; stopifnot("observed"%in%names(x),!anyDuplicated(x,by=c("site","hour")),!anyNA(x$hour))
vs <- setdiff(names(x)[vapply(x,is.numeric,NA)],"observed"); sh <- grep("^share_",vs,value=TRUE); vs <- setdiff(vs,sh)
# only hours used before (R holds the observed response for every hour with a valid size distribution; z's filters are applied through Z's days)
h <- merge(z_hours <- merge(unique(m[smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0&!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC")),.(site,hour,day=as.integer(local_std_day))]),R,by=c("site","hour")),x,by=c("site","hour"))
cat("\nHours matched:",nrow(h),"of",nrow(z_hours),"  observed column against my own V3: correlation",round(cor(h$observed,h$V3,use="complete.obs"),5),", ratio range",signif(range(h$observed/h$V3,na.rm=TRUE),4),"\n")
vv <- c("observed",vs); day <- h[,c(.(n=.N),lapply(.SD,function(v) if(sum(is.finite(v)&v>0)>=18) log(mean(v[is.finite(v)&v>0])) else NA_real_)),by=.(site,day),.SDcols=vv]
if(length(sh)) day <- merge(day,h[,lapply(.SD,mean,na.rm=TRUE),by=.(site,day),.SDcols=sh],by=c("site","day"))
D <- merge(Z[site%in%S3],day,by=c("site","day")); cat("Matched days",nrow(Z[site%in%S3]),"; with each version:",paste(vv,vapply(vv,function(v) sum(is.finite(D[[v]])),0),collapse=", "),"\n")
for(u in sh) set(D,j=u,value=log(pmax(D[[u]],1e-3)))
D0 <- D; res <- list(); runs <- c(list(C="C"),setNames(as.list(setdiff(vs,c("constant","C"))),setdiff(vs,c("constant","C"))))
for(v in runs) { k <- c("observed","constant",v); D <- D0[complete.cases(D0[,..k])]; cat("\n\n######## Version",v,"\n"); n <- D[,.(days=.N,weeks=uniqueN(week),months=uniqueN(mon)),by=site]; print(n)
  cat("Correlation of the logged response with observed, by site\n"); print(D[,lapply(.SD,function(u) round(cor(u,observed),3)),by=site,.SDcols=c("constant",v)])
  keep <- D[,.N,by=.(site,mon)]; if(nrow(n)<3|any(n$days<40|n$months<3)) { cat("Too few days or months for the held-out test at one or more sites\n"); st <- n[days>=40&months>=3,site]; if(length(st)<2) next; D <- D[site%in%st] }
  r <- score_sets(D,c(setNames(as.list(k),k),setNames(list(c("observed",paste0("share_",v))[c(TRUE,paste0("share_",v)%in%sh)]),paste("observed + share",v))),B=2000,BR=1000,label=paste("Version",v)); show_sets(r)
  kk <- score_sets(D,setNames(as.list(c("constant",v)),c("constant",v)),B=2000,BR=1000,label=paste("Version",v,"against constant")); print(kk[from=="constant",.(question,test,site,change=round(change,3),lo=round(lo,3),hi=round(hi,3),refit_lo=round(refit_lo,3),refit_hi=round(refit_hi,3))],nrows=40); res <- c(res,list(r,kk)) }
## Two checks added after a first run on the 213 days that every version covers
ok <- fread(file.path(ROOT,"ascent_purpleair/mechanism/output/K3_fit_days.csv"))[method=="C"&ok==TRUE,.(site,day=as.integer(as.Date(day)))]; G <- merge(D0,ok,by=c("site","day"))[complete.cases(observed,constant,C)]
cat("\n\n######## Version C, only days when its fit was acceptable\n"); print(G[,.(days=.N,months=uniqueN(mon)),by=site]); r <- score_sets(G,list(observed="observed",constant="constant",C="C"),B=2000,BR=1000,label="Version C, good fits"); show_sets(r); res <- c(res,list(r))
ca <- fread(O("el_B_days.csv"))[is.finite(Ca)&Ca>0,.(site,day,Ca)]; K <- merge(D0,ca,by=c("site","day"))[complete.cases(observed,C)][,lCa:=log(Ca/1000/nr)]
cat("\n\n######## Calcium as the outside constraint (calcium over organics + sulfate + nitrate)\n"); print(K[,.(days=.N,months=uniqueN(mon)),by=site]); r <- score_sets(K,list(observed="observed",Ca="lCa",`observed + Ca`=c("observed","lCa"),`C + Ca`=c("C","lCa")),B=2000,BR=1000,label="Calcium"); show_sets(r); res <- c(res,list(r))
fwrite(rbindlist(res),O("ex_calibration.csv"))
cat("\nDONE\n")
