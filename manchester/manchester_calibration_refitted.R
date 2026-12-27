# Manchester, calibration on the days with particle size and composition: intervals with all models refitted.
# Same days, models and scores as part 4 of manchester_flags_counter_calibration.R, whose intervals keep the predictions fixed.
# Here weeks are resampled 2,000 times, and in each resample the models are fitted again with each month left out in turn.
# Reads manchester_calibration_days.csv and manchester_calibration_replication.csv; writes manchester_calibration_refitted.csv. Run in this folder.
suppressPackageStartupMessages({library(data.table); library(parallel)}); setDTthreads(1)
a <- commandArgs(TRUE); BB <- if(length(a)) as.integer(a[1]) else 2000L; old <- fread("manchester_calibration_replication.csv"); dd <- fread("manchester_calibration_days.csv")
lomo <- function(mon,y,X) { p <- numeric(length(y)); for(m in unique(mon)) { i <- mon==m; if(sum(!i)<ncol(X)+5) { p[i] <- NA; next }; b <- qr.coef(qr(X[!i,,drop=FALSE]),y[!i]); b[is.na(b)] <- 0; p[i] <- X[i,,drop=FALSE]%*%b }; p }
SETS <- list(M1=NULL,M2="lR",M3=c("sulf","nitr"),M4=c("lR","sulf","nitr"))
score <- function(d,extra) { y <- d$lpa-d$ltg; r2 <- function(e) 1-sum(e^2)/sum((y-mean(y))^2)
  c(vapply(SETS,function(s) { P <- function(t,x) lomo(d$mon,d[[t]],as.matrix(cbind(1,d[,c(x,"rh","rh2","temp",s,extra),with=FALSE])))
    p <- P("ltg","lpa"); c(R2_bias=r2(P("B","ltg")-y),R2_calib=r2(p-d$ltg),MAE=mean(abs(exp(p)-exp(d$ltg)))) },numeric(3))) }
run <- function(lab,d,Rv,target="ref",extra=NULL) { d <- copy(d); d[,`:=`(lR=log(get(Rv)),lpa=log(pa),ltg=log(get(target)))]; d[,B:=lpa-ltg]
  set.seed(1); g <- split(seq_len(nrow(d)),d$wk); w <- lapply(seq_len(BB),function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE))
  e <- score(d,extra); Z <- do.call(rbind,mclapply(w,function(i) score(d[i],extra),mc.cores=max(1L,detectCores()-4L),mc.set.seed=FALSE)); stopifnot(nrow(Z)==BB)
  R <- CJ(measure=1:3,model=1:4); R[,j:=(model-1L)*3L+measure]
  rbindlist(lapply(seq_len(nrow(R)),function(k) { j <- R$j[k]; j1 <- R$measure[k]; v <- Z[,j]; ch <- Z[,j]-Z[,j1]; q <- function(x,p) unname(quantile(x,p,na.rm=TRUE))
    data.table(version=lab,days=nrow(d),months=uniqueN(d$mon),measure=c("R2_bias","R2_calibration","MAE_calibration")[j1],model=names(SETS)[R$model[k]],value=e[j],value_lo=q(v,.025),value_hi=q(v,.975),change_from_M1=e[j]-e[j1],change_lo=q(ch,.025),change_hi=q(ch,.975),resamples=sum(!is.na(ch))) })) }
ds <- dd[nRs>=18]; dfi <- dd[nRf>=18]; ds[,`:=`(p2=as.numeric(per=="Sep 2020 to 23 Aug 2021"),p3=as.numeric(per=="from 24 Aug 2021"))]
O <- list(run("1. SMPS sizes, FIDAS reference (main)",ds,"Rs"))
for(p in unique(ds$per)) O[[length(O)+1]] <- run(paste("1.",p),ds[per==p],"Rs")
O <- c(O,list(run("1. with period intercepts",ds,"Rs",extra=c("p2","p3")),run("2. SMPS sizes, ACSM + black carbon mass as target",ds[!is.na(mass)&mass>=1],"Rs","mass"),
  run("3. FIDAS sizes, FIDAS reference (shared errors)",dfi,"Rf"),run("3. FIDAS sizes on the SMPS days",dfi[day%in%ds$day],"Rf")))
R <- rbindlist(O)
# The estimates must equal those of the existing table; only the intervals differ.
o <- melt(old[,.(version,model,R2_bias,R2_calibration=R2_calib,MAE_calibration=MAE)],id.vars=c("version","model"),variable.name="measure",value.name="v0",variable.factor=FALSE)
x <- merge(R,o,by=c("version","model","measure")); stopifnot(nrow(x)==nrow(R),nrow(R)==nrow(o),max(abs(x$value-x$v0))<1e-8); cat("Estimates equal the existing table in",nrow(x),"rows\n")
for(k in c("value","value_lo","value_hi","change_from_M1","change_lo","change_hi")) set(R,j=k,value=signif(R[[k]],6)); fwrite(R,"manchester_calibration_refitted.csv")
options(width=200); print(R[measure!="R2_calibration"&model!="M1",.(version,days,measure,model,value,change_from_M1,change_lo,change_hi,resamples)],nrows=100)
