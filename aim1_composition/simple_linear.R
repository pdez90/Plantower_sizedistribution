# simple_linear.R      EXPLORATORY (chosen after results were seen): the simple linear calibration beside the logarithmic baseline, nonlinear models and EPA correction.
# Model, comparisons and reading rules: simple_linear_plan.md. Same days, folds, weights and week draws as flexible_models_check.R.
# Run: Rscript simple_linear.R <folder of the R pipeline or Plantower_size> <output folder> <folder with flexible_models_functions.R>
suppressPackageStartupMessages({library(data.table); library(parallel); library(mgcv)}); a <- commandArgs(TRUE); ROOT <- a[1]; OUT <- a[2]; FM <- a[3]; options(width=200); RNGkind("L'Ecuyer-CMRG"); NC <- detectCores()
## Daily data exactly as in water_uptake_test.R (composition_transfer.R quality control)
rd <- function(f) as.data.table(if(requireNamespace("arrow",quietly=TRUE)) arrow::read_parquet(f) else nanoparquet::read_parquet(f))
S5 <- c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville"); S3 <- S5[1:3]
m <- rd(file.path(ROOT,"ascent_purpleair/output/merged_hourly.parquet"))[site%in%S5]; m[,pa:=(pa_cf1_a+pa_cf1_b)/2]
hl <- m[pa_n_readings>=23&!is.na(pa),.(fail=mean(pa_ab_fail%in%TRUE)),by=.(site,station)]
m <- m[pa_n_readings>=23&!is.na(pa)&!(pa_ab_fail%in%TRUE)][hl[fail<=.10,.(site,station)],on=.(site,station),nomatch=0]
g <- m$acsm_qc%in%1; for(v in list(c("org","organics"),c("so4","sulfate"),c("no3","nitrate"))) set(m,j=v[1],value=fifelse(g,m[[paste0("acsm_",v[2],"_STP_ug_m3")]],NA_real_))
h <- m[,.(pa=median(pa),rh=median(pa_rh,na.rm=TRUE)/100,tc=median(pa_temp_c,na.rm=TRUE),ref=ref_pm25[1],org=org[1],so4=so4[1],no3=no3[1]),by=.(site,hour,day=as.integer(local_std_day))]
h <- h[!is.na(pa)&!is.na(ref)&is.finite(rh)&is.finite(tc)]; mn <- function(x) if(all(is.na(x))) NA_real_ else max(mean(x,na.rm=TRUE),0)
D <- h[,.(hours=.N,hc=sum(!is.na(org)&!is.na(so4)&!is.na(no3)),pa=mean(pa),ref=mean(ref),rh=mean(rh),tc=mean(tc),org=mn(org),so4=mn(so4),no3=mn(no3)),by=.(site,day)][hours>=18&hc>=18&pa>=1&ref>=1][,nr:=org+so4+no3][nr>.2]
D[,`:=`(s_so4=so4/nr,s_no3=no3/nr,lp=log(pa),ly=log(ref),week=floor((day+3)/7),mon=format(as.Date(day,origin="1970-01-01"),"%Y-%m"))]
pm <- fread(file.path(ROOT,"aim1_composition/output/baseline_pred_months.csv")); ps <- fread(file.path(ROOT,"aim1_composition/output/baseline_pred_stations.csv")); V <- fread(file.path(ROOT,"aim1_composition/output/connect_days.csv"))[,.(site,day,lR=V3)]   # V3 is the log of the daily mean modeled response
O5 <- unique(ps$site); G5 <- D[order(factor(site,O5),day)]; C <- merge(D[site%in%S3],V,by=c("site","day"))[paste(site,day)%in%paste(pm$site,pm$day)][order(factor(site,S3),day)]
stopifnot(nrow(G5)==1176,nrow(C)==533,all(G5$day==ps$day),all(C$day==pm$day),max(abs(G5$ref-ps$ref))<1e-6); C[,V3:=lR]
## Model functions of flexible_models_check.R (fits, tuning, week draws)
source(file.path(FM,"flexible_models_functions.R"))
## Calibrations in ug/m3: reference = a + b PurpleAir [+ terms]
LIN <- list(`Simple linear`=character(),`Simple linear + size`="lR",`Simple linear + composition`=c("s_so4","s_no3"),`Simple linear + both`=c("lR","s_so4","s_no3"),`Simple linear + RH`="rh")
sl <- function(d,x,test,minn=0) { X <- cbind(1,d$pa,if(length(x)) as.matrix(d[,..x])); p <- rep(NA_real_,nrow(d))
  if(test=="months") for(s in unique(d$site)) for(mo in unique(d$mon[d$site==s])) { i <- which(d$site==s&d$mon==mo); j <- which(d$site==s&d$mon!=mo); if(length(j)<=minn) next; p[i] <- X[i,,drop=FALSE]%*%.lm.fit(X[j,],d$ref[j])$coefficients }
  else for(s in unique(d$site)) { i <- which(d$site==s); j <- which(d$site!=s); w <- sqrt(1/as.vector(table(d$site[j])[d$site[j]])); p[i] <- X[i,]%*%.lm.fit(X[j,]*w,d$ref[j]*w)$coefficients }; p }
EPA <- function(d) .524*d$pa-.0862*100*d$rh+5.75
allp <- function(d,test,H=NULL,minn=0) { nl <- if(test=="months") months_pred(d,"Nonlinear",character(),"cal",H=H,minn=minn) else sites_pred(d,"Nonlinear",character(),H=H); f <- function(ty,ae) exp(if(test=="months") months_pred(d,ty,ae,"cal",minn=minn)$P else sites_pred(d,ty,ae)$P); S <- if(test=="months") LIN else LIN[c(1,3,5)]
  P <- cbind(sapply(S,function(x) sl(d,x,test,minn)),`Logarithmic baseline`=f("Linear",character()),GAM=f("GAM",character()),Nonlinear=exp(nl$P),EPA=EPA(d)); list(P=P,H=nl$H) }
mae <- function(d,P,ix) { a <- vapply(ix,function(i) colMeans(abs(P[i,,drop=FALSE]-d$ref[i]),na.rm=TRUE),numeric(ncol(P))); cbind(a,Mean=rowMeans(a)) }
p1 <- allp(C,"months"); p2 <- allp(G5,"stations"); chk <- c(max(abs(p1$P[,"Logarithmic baseline"]-pm[["Linear|M1"]])),max(abs(p1$P[,"GAM"]-pm[["GAM|M1"]])),max(abs(p1$P[,"Nonlinear"]-pm[["Nonlinear|M1"]])),max(abs(p2$P[,"Logarithmic baseline"]-ps[["Linear|M1"]])),max(abs(p2$P[,"GAM"]-ps[["GAM|M1"]])),max(abs(p2$P[,"Nonlinear"]-ps[["Nonlinear|M1"]])))
cat("Largest differences from saved predictions (ug/m3), months then stations; log, additive, nonlinear:",signif(chk,2),"\n"); stopifnot(max(chk)<.02)
e1 <- mae(C,p1$P,ixf(C,S3)); e2 <- mae(G5,p2$P,ixf(G5,O5)); cat("\nMAE, months excluded\n"); print(round(e1,3)); cat("\nMAE, stations excluded\n"); print(round(e2,3)); fwrite(rbind(data.table(test="months",model=rownames(e1),e1),data.table(test="stations",model=rownames(e2),e2),fill=TRUE),file.path(OUT,"simple_linear_mae.csv"))
cat("\nSimple linear coefficients, stations excluded in turn (intercept, slope)\n"); print(round(sapply(O5,function(s) { j <- G5$site!=s; w <- 1/as.vector(table(G5$site[j])[G5$site[j]]); coef(lm(ref~pa,G5[j],weights=w)) }),2))
BR <- 500; D1 <- draws(C,S3,4000,21)[1:BR]; D2 <- draws(G5,O5,4000,22)[1:BR]; t0 <- Sys.time()
one <- function(d,j,test,H,S) { z <- d[unlist(j,use.names=FALSE)]; mae(z,allp(z,test,H,if(test=="months") 40 else 0)$P,ixf(z,S)) }
R1 <- mclapply(D1,function(j) one(C,j,"months",p1$H,S3),mc.cores=NC,mc.preschedule=FALSE); R2 <- mclapply(D2,function(j) one(G5,j,"stations",p2$H,O5),mc.cores=NC,mc.preschedule=FALSE); saveRDS(list(R1,R2),file.path(OUT,"simple_linear_refits.rds")); cat("\nRefits:",sum(sapply(R1,is.matrix)),sum(sapply(R2,is.matrix)),"minutes:",round(as.numeric(difftime(Sys.time(),t0,units="mins")),1),"\n"); R1 <- Filter(is.matrix,R1); R2 <- Filter(is.matrix,R2)
CP <- list(c("Simple linear","Logarithmic baseline"),c("GAM","Simple linear"),c("Nonlinear","Simple linear"),c("Simple linear","EPA"),c("GAM","Logarithmic baseline"),c("Nonlinear","Logarithmic baseline"),c("Simple linear + size","Simple linear"),c("Simple linear + composition","Simple linear"),c("Simple linear + both","Simple linear"),c("Simple linear + RH","Simple linear"),c("Simple linear + RH","EPA"))
A <- rbindlist(lapply(c("months","stations"),function(t) { e <- if(t=="months") e1 else e2; R <- if(t=="months") R1 else R2; S <- if(t=="months") S3 else O5; rbindlist(lapply(CP,function(p) if(all(p%in%rownames(e))) rbindlist(lapply(c(S,"Mean","Mean without Rubidoux","Mean without LookRock"),function(s) { k <- if(s=="Mean") S else if(grepl("without",s)) setdiff(S,sub(".* ","",s)) else s; f <- function(x) mean(x[p[2],k]-x[p[1],k]); q <- quantile(sapply(R,f),c(.025,.975),na.rm=TRUE,names=FALSE); data.table(test=t,model=p[1],against=p[2],site=s,MAE_model=mean(e[p[1],k]),MAE_against=mean(e[p[2],k]),reduction=f(e),lo=q[1],hi=q[2]) })))) }))
fwrite(A,file.path(OUT,"simple_linear_comparisons.csv")); A[,x:=sprintf("%+.2f (%+.2f, %+.2f)",reduction,lo,hi)]; for(t in c("months","stations")) { cat("\n## Reduction in MAE, positive = first model better;",t,"\n"); print(dcast(A[test==t],factor(paste(model,"vs",against),unique(paste(model,"vs",against)))~factor(site,unique(site)),value.var="x")) }; cat("DONE\n")
