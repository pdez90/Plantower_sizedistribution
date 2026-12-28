# common_model.R: the same physical model evaluation at every site, and transfer between sites. Plan: plan_common_model.md
# Rscript common_model.R <main folder> <London folder> <output folder> [Manchester weather file]
# Needs the stages v3 (hourly_bins.rds), manchester and london. From london/ it reads london_hourly_air.csv, uk_air_smps_15min.csv.gz, manchester_pa_weather.csv, code from 3_london_test.R,
#   and london_test_log.txt, for the time shift between the UK-AIR and PurpleAir hours. Only run_all_london.R writes that log, so run the whole London stage first, not single London scripts.
# common_local.csv and common_checks.csv give two 95% intervals for every difference in RMSE, from the same 2,000 resamples of weeks. The paper uses *_refit_lo and *_refit_hi: all models fitted again in every resample.
#   *_fixed_lo and *_fixed_hi keep the predictions of the excluded months fixed; they are narrower and are given for comparison. See R/refitted_rmse.R.
suppressMessages(library(data.table)); a <- commandArgs(TRUE); PIPE <- a[1]; UK <- a[2]; OUT <- a[3]; WX <- if(length(a)>3) a[4] else file.path(UK,"manchester_pa_weather.csv"); options(width=230,datatable.print.nrows=400); setDTthreads(4)
source(file.path(PIPE,"R/refitted_rmse.R")); lg <- file.path(UK,"london_test_log.txt"); if(!file.exists(lg)) stop(lg," is missing. Run the whole London stage first (Rscript run_all.R london)")
LO <- .0165; HI <- .6045; KAPPA <- .30; NB1 <- 2000; NB2 <- 1000; gz <- function(f) fread(cmd=paste("gzip -dc",shQuote(f)))
src <- readLines(file.path(UK,"3_london_test.R")); eval(parse(text=src[grep("^qsca",src):grep("^TF<-",src)]))   # Mie code and response curves, the same as in the UK analysis
es <- function(t) 6.1094*exp(17.625*t/(t+243.04)); utc <- function(x) as.POSIXct(x,tz="UTC")
## hours: time, day, pa, ref, rh, temp and the counts per bin
sites <- list(); put <- function(n,h,X,D) { k <- D>=LO&D<=HI; o <- complete.cases(h[,.(pa,ref,rh,temp)])&rowSums(is.na(X[,k]))==0; sites[[n]] <<- list(h=h[o],X=X[o,k],D=D[k]) }
b <- readRDS(file.path(PIPE,"ascent_purpleair/mechanism/primary_v3/output/hourly_bins.rds")); NM <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",LaCasa="Denver La Casa")
for(s in names(NM)) { i <- which(b$h$site==s); h <- b$h[i]; put(NM[s],h[,.(time=hour,day=as.IDate(as.Date(day,origin="1970-01-01")),pa,ref,rh=pa_rh,temp=pa_temp_c)],b$N[i,],b$um) }
A <- fread(file.path(UK,"london_hourly_air.csv")); A[,time:=utc(time)]; S <- gz(file.path(UK,"uk_air_smps_15min.csv.gz")); dc <- grep("^d[0-9]",names(S),value=TRUE)
for(cc in dc) if(is.character(S[[cc]])) set(S,j=cc,value=as.numeric(sub("^<0$","0",S[[cc]])))
S[,end:=as.POSIXct(as.Date(date,"%d/%m/%Y"),tz="UTC")+as.integer(substr(time,1,2))*3600+as.integer(substr(time,4,5))*60]; S <- S[complete.cases(S[,..dc])]
SHIFT <- as.integer(sub("shift used ","",grep("^shift used",readLines(file.path(UK,"london_test_log.txt")),value=TRUE)[1])); if(is.na(SHIFT)) SHIFT <- as.integer(sub(".*shift used ([-0-9]+).*","\\1",grep("shift used",readLines(file.path(UK,"london_test_log.txt")),value=TRUE)[1]))
S[,hr:=as.POSIXct(ceiling(as.numeric(end)/3600-1e-6)*3600,tz="UTC",origin="1970-01-01")+SHIFT*3600]; H <- S[,c(.(n=.N),lapply(.SD,mean)),by=.(time=hr),.SDcols=dc][n>=3]
h <- merge(A[,.(time,pa=pa_med,ref=PM2.5,rh=pa_rh,temp=pa_temp)],H[,.(time,row=.I)],by="time"); put("London",h[,.(time,day=as.IDate(time),pa,ref,rh,temp)],as.matrix(H[h$row,..dc]),as.numeric(sub("d","",dc))/1000)
M <- fread(file.path(UK,"../manchester/hourly_air.csv")); M[,time:=utc(time)]; W <- fread(WX); W[,time:=utc(time)]; M <- merge(M[,.(time,pa=pa_med,ref=PM2.5)],W[,.(time,rh=pa_rh,temp=pa_temp)],by="time")
S1 <- gz(file.path(UK,"../manchester/smps_hourly.csv.gz")); S1[,time:=utc(time)]; S1 <- S1[n>=9]; mc <- grep("^d[0-9]",names(S1),value=TRUE); for(v in mc) set(S1,which(is.na(S1[[v]])),v,0); h <- merge(M,S1[,.(time,row=.I)],by="time")   # empty size bins lie outside the range measured that month: sums cover the measured range
put("Manchester",h[,.(time,day=as.IDate(time),pa,ref,rh,temp)],as.matrix(S1[h$row,..mc])/64,as.numeric(sub("d","",mc))/1000)
## daily predictors
signals <- function(s,kappa) { D <- s$D; X <- s$X; v <- pi/6*D^3; o <- data.table(vol=as.vector(X%*%v),v05=as.vector(X[,D<.5]%*%v[D<.5])); m0 <- complex(real=1.52,imaginary=.002)
  C <- pi/4*D^2*qsca(D,m0); o[,`:=`(fig5=as.vector(X%*%(C*TF$fig5(D))),noatt=as.vector(X%*%(C*TF$fig5_noatt(D))))]
  rl <- s$h[,pmin(100,rh*es(temp)/es(temp+2.1))]; aw <- pmin(rl/100,.95); g <- round((1+kappa*aw/(1-aw))^(1/3),2); w5 <- wn <- numeric(nrow(X))
  for(u in unique(g)) { j <- which(g==u); Dw <- D*u; q <- qsca(Dw,(m0+1.33*(u^3-1))/u^3)*pi/4*Dw^2; w5[j] <- X[j,,drop=FALSE]%*%(q*TF$fig5(Dw)); wn[j] <- X[j,,drop=FALSE]%*%(q*TF$fig5_noatt(Dw)) }
  o[,`:=`(wet5=w5,wetn=wn,rl=rl,g=g)][] }
PR <- c(vol="Total volume",v05="Volume below 0.5 um",fig5="Figure 5 model",noatt="No attenuation",wet5="Figure 5 with water at laser RH",wetn="No attenuation, water at laser RH"); MET <- c("rh","rh2","temp")
days <- function(s,kappa=KAPPA) { d <- cbind(s$h[,.(day,pa,ref,rh=rh/100,temp)],signals(s,kappa)); d[,n:=.N,by=day]; d <- d[n>=18,lapply(.SD,mean),by=day][order(day)]; d <- d[pa>0&vol>0&fig5>0]
  d[,`:=`(rh2=rh^2,mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),y=log(pa))]; for(p in names(PR)) set(d,j=p,value=log(d[[p]])); d[] }
P3 <- c("Manchester, to Aug 2020","Manchester, Sep 2020 to 23 Aug 2021","Manchester, from 24 Aug 2021"); per <- function(x) P3[1+(x>as.IDate("2020-08-31"))+(x>=as.IDate("2021-08-24"))]
all_sites <- function(kappa) { Z <- lapply(sites,days,kappa=kappa); m <- Z$Manchester; Z$Manchester <- NULL; for(p in P3) Z[[p]] <- m[per(day)==p]; Z[c(P3,"London","Rubidoux","Look Rock","South DeKalb","Denver La Casa")] }
XX <- function(d,xs) as.matrix(cbind(1,d[,..xs])); fit <- function(X,y,w=NULL) { if(!is.null(w)) { X <- X*sqrt(w); y <- y*sqrt(w) }; b <- qr.coef(qr(X),y); b[is.na(b)] <- 0; b }
lomo <- function(d,xs) { X <- XX(d,xs); e <- numeric(nrow(d)); for(m in unique(d$mon)) { i <- d$mon==m; e[i] <- X[i,,drop=FALSE]%*%fit(X[!i,,drop=FALSE],d$y[!i])-d$y[i] }; e }
draw <- function(d) { g <- split(seq_len(nrow(d)),d$wk); unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE) }
rm2 <- function(E) sqrt(colMeans(E^2)); ci <- function(M) apply(M,1,quantile,c(.025,.975)); MOD <- c(weather="Weather only",PR)
local <- function(d,n) { E <- cbind(weather=lomo(d,MET),sapply(names(PR),function(p) lomo(d,c(p,MET)))); r <- rm2(E); W <- week_draws(d$wk,NB1,1); R <- refitted_rmse(XX(d,MET),as.matrix(d[,names(PR),with=FALSE]),d$y,d$mon,d$wk,W,none=TRUE); k <- c("none",names(PR)); stopifnot(abs(R$est[k]-r)<1e-9)
  q <- function(M,ref) apply(M[,k]-M[,ref],2,q95r); v1 <- q(R$refit,"vol"); v0 <- q(R$fixed,"vol"); f1 <- q(R$refit,"fig5"); f0 <- q(R$fixed,"fig5")
  data.table(site=n,days=nrow(d),months=uniqueN(d$mon),sd_ln_pa=sd(d$y),model=MOD,R2=1-colSums(E^2)/sum((d$y-mean(d$y))^2),RMSE=r,vs_volume=r-r["vol"],vs_volume_refit_lo=v1[1,],vs_volume_refit_hi=v1[2,],vs_volume_fixed_lo=v0[1,],vs_volume_fixed_hi=v0[2,],
    vs_figure5=r-r["fig5"],vs_figure5_refit_lo=f1[1,],vs_figure5_refit_hi=f1[2,],vs_figure5_fixed_lo=f0[1,],vs_figure5_fixed_hi=f0[2,],slope=c(NA,sapply(names(PR),function(p) fit(XX(d,c(p,MET)),d$y)[2])),resamples_not_fitted=R$failed) }
sets <- function(met) c(list(weather=met),lapply(setNames(names(PR),names(PR)),function(p) c(p,met)))
transfer <- function(Z,tr,te,met=MET) { SS <- if(length(met)) sets(met) else sets(met)[-1]; T <- Z[tr]; d <- Z[[te]]; Xt <- lapply(SS,function(s) lapply(T,XX,xs=s)); Xe <- lapply(SS,XX,d=d)
  go <- function(it,j) sapply(names(SS),function(m) { X <- do.call(rbind,Map(function(x,i) x[i,,drop=FALSE],Xt[[m]],it)); y <- unlist(Map(function(t,i) t$y[i],T,it)); w <- rep(1/lengths(it),lengths(it)); as.vector(Xe[[m]][j,,drop=FALSE]%*%fit(X,y,w))-d$y[j] })
  f <- function(E) { me <- colMeans(E); r <- rm2(E); s <- sqrt(pmax(r^2-me^2,0)); rbind(r,me,s) }; E <- go(lapply(T,function(t) seq_len(nrow(t))),seq_len(nrow(d))); o <- f(E); set.seed(1)
  B <- replicate(NB2,f(go(lapply(T,draw),draw(d)))); q <- function(k,ref=NULL) { m <- B[k,,]; if(!is.null(ref)) m <- sweep(m,2,m[ref,]); ci(m) }; r <- q(1); me <- q(2); s <- q(3); dr <- q(1,"vol"); ds <- q(3,"vol"); df <- q(3,"fig5")
  L <- sapply(SS,function(x) sqrt(mean(lomo(d,x)^2)))
  data.table(train=if(length(tr)>1) "All other sites" else tr,test=te,weather=length(met)>0,model=MOD[names(SS)],train_days=sum(sapply(T,nrow)),test_days=nrow(d),R2=1-colSums(E^2)/sum((d$y-mean(d$y))^2),RMSE=o[1,],RMSE_lo=r[1,],RMSE_hi=r[2,],mean_error=o[2,],me_lo=me[1,],me_hi=me[2,],
    RMSE_shape=o[3,],sh_lo=s[1,],sh_hi=s[2,],shape_vs_volume=o[3,]-o[3,"vol"],sv_lo=ds[1,],sv_hi=ds[2,],shape_vs_figure5=o[3,]-o[3,"fig5"],sf_lo=df[1,],sf_hi=df[2,],RMSE_local=L) }
Z <- all_sites(KAPPA); r3 <- function(x) x[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)]
D0 <- rbindlist(lapply(names(Z),function(s) Z[[s]][,.(site=s,days=.N,months=uniqueN(mon),first=min(day),last=max(day),pa=median(pa),volume_per_reference=median(exp(vol)/ref),housing_rh=median(rh)*100,laser_rh=median(rl),growth=median(g),sd_ln_pa=sd(y))])); cat("\nDays\n"); print(r3(D0)); fwrite(D0,file.path(OUT,"common_days.csv"))
T1 <- rbindlist(lapply(names(Z),function(n) local(Z[[n]],n))); cat("\nTable 1. Local, excluded months\n"); print(r3(T1)); fwrite(T1,file.path(OUT,"common_local.csv")); cat("\nR2\n"); print(r3(dcast(T1,factor(site,names(Z))~factor(model,MOD),value.var="R2"))); cat("\nRMSE\n"); print(r3(dcast(T1,factor(site,names(Z))~factor(model,MOD),value.var="RMSE")))
MAIN <- names(Z)[-(2:3)]; T2 <- list(); add <- function(...) T2[[length(T2)+1]] <<- transfer(Z,...)
for(w in c(TRUE,FALSE)) { mt <- if(w) MET else character(0); for(te in MAIN) { for(tr in setdiff(MAIN,te)) add(tr,te,mt); add(setdiff(MAIN,te),te,mt) } }
for(p in P3[2:3]) for(s in setdiff(MAIN,P3[1])) { add(p,s); add(s,p) }
T2 <- rbindlist(T2); fwrite(T2,file.path(OUT,"common_transfer.csv")); cat("\nTable 2. Transfer, with RH and temperature\n"); print(r3(T2[weather==TRUE&model%in%MOD[c("weather","vol","fig5","noatt")],.(train,test,model,R2,RMSE,mean_error,me_lo,me_hi,RMSE_shape,sh_lo,sh_hi,RMSE_local)]))
cat("\nShape, mean over the 30 site pairs\n"); print(r3(T2[train%in%MAIN&test%in%MAIN,.(RMSE=mean(RMSE),abs_mean_error=mean(abs(mean_error)),shape=mean(RMSE_shape),local=mean(RMSE_local),pairs=.N,shape_ok=sum(RMSE_shape<=1.25*RMSE_local),level_ok=sum(abs(mean_error)<=.1)),by=.(weather,model)]))
K <- rbindlist(lapply(c(.2,.4),function(k) { z <- all_sites(k); rbindlist(lapply(names(z),function(n) local(z[[n]],n)))[,kappa:=k] }))[model%in%MOD[c("wet5","wetn")]]
f <- file.path(PIPE,"ascent_purpleair/output/look_rock_false_saturation_days.csv"); if(file.exists(f)) { x <- fread(f); z <- Z[["Look Rock"]][!as.integer(day)%in%x$day]; K <- rbind(K,local(z,"Look Rock, days with false saturation left out")[,kappa:=KAPPA]) }
fwrite(K,file.path(OUT,"common_checks.csv")); cat("\nChecks\n"); print(r3(K)); cat("\nDONE\n")
