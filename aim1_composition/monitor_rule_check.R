# monitor_rule_check.R
# Does the gain from size at Rubidoux, seen with the ASCENT-named monitor (384 days), come from the monitor or from the days?
# Same site-days, folds and models for both monitor rules. Held-out months within station. Approved on 2026-12-23, after the main results were known.
# Run: Rscript monitor_rule_check.R      Writes output/monitor_check_* only (the sourced data step rewrites composition_transfer.R's own outputs, unchanged).
HERE1 <- "./aim1_composition"
source(file.path(HERE1,"matched_days.R"))   # Z (median of valid monitors), Zn (ASCENT-named)
library(parallel); NC <- 14; RNGkind("L'Ecuyer-CMRG"); set.seed(5); options(width=200)
M4 <- c("M1","M2","M3","M4"); q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE); B <- 4000; BR <- 1000
A <- copy(Zn[site%in%S3]); C <- copy(Z[site%in%S3]); k <- merge(A[,.(site,day)],C[,.(site,day)],by=c("site","day"))
cat("Days: named",nrow(A)," median",nrow(C)," in both",nrow(k),"\n"); print(k[,.(days=.N,weeks=uniqueN(floor((day+3)/7))),by=site])
ord <- function(d) d[order(factor(site,S3),day)]; SETS <- list(`named monitor`=ord(merge(A,k,by=c("site","day"))),`median, same days`=ord(merge(C,k,by=c("site","day"))),`median, all 533 days`=ord(C))
stopifnot(identical(SETS[[1]][,.(site,day)],SETS[[2]][,.(site,day)]),all.equal(SETS[[1]]$ref,SETS[[2]]$ref,tolerance=.2))
X <- function(d) { w <- cbind(1,d$lp,d$rh,d$rh^2,d$tc); s <- cbind(d$s_so4,d$s_no3); list(w,cbind(w,d$V3),cbind(w,s),cbind(w,d$V3,s)) }
pred <- function(d,minn=0) { x <- X(d); P <- matrix(NA_real_,nrow(d),4); for(s in S3) { i <- which(d$site==s); for(m in unique(d$mon[i])) { a <- i[d$mon[i]==m]; b <- setdiff(i,a); if(uniqueN(d$mon[b])<2||length(b)<=minn) next; for(j in 1:4) P[a,j] <- x[[j]][a,,drop=FALSE]%*%.lm.fit(x[[j]][b,],d$ly[b])$coefficients } }; P }
st <- function(d,P,ix) sapply(ix,function(i) { e <- P[i,,drop=FALSE]; c(colMeans(abs(exp(e)-d$ref[i]),na.rm=TRUE),sqrt(colMeans((e-d$ly[i])^2,na.rm=TRUE))) })   # rows 1-4 MAE, 5-8 log RMSE
mn3 <- function(a) cbind(a,Mean=rowMeans(a)); PR <- list(); out <- list(); bym <- list(); BO <- list()
for(n in names(SETS)) { d <- SETS[[n]]; P <- pred(d); if(anyNA(P)) cat("days without a prediction in",n,":",sum(is.na(P[,1])),"\n"); PR[[n]] <- P
  ix <- lapply(setNames(S3,S3),function(s) which(d$site==s)); wk <- lapply(ix,function(i) split(i,d$week[i])); e <- mn3(st(d,P,ix)); set.seed(5)
  dr <- lapply(1:B,function(b) lapply(wk,function(w) unlist(w[sample.int(length(w),replace=TRUE)],use.names=FALSE)))           # same draws for the two 384-day sets
  f <- mclapply(dr,function(j) mn3(st(d,P,j)),mc.cores=NC); BO[[n]] <- f
  r <- mclapply(dr[1:BR],function(j) { z <- d[unlist(j)]; mn3(st(z,pred(z,12),lapply(setNames(S3,S3),function(s) which(z$site==s)))) },mc.cores=NC); r <- r[!vapply(r,inherits,NA,"try-error")]
  for(s in colnames(e)) for(j in 1:4) for(v in 0:1) { g <- function(a) a[1+4*v,s]-a[j+4*v,s]; F <- q95(vapply(f,g,0)); R <- q95(vapply(r,g,0)); out[[length(out)+1]] <- data.table(set=n,site=s,model=M4[j],measure=c("MAE","log RMSE")[v+1],value=e[j+4*v,s],cut_vs_M1=g(e),lo=F[1],hi=F[2],refit_lo=R[1],refit_hi=R[2],refit_n=length(r)) }
  bym[[n]] <- cbind(d[,.(site,mon,ref)],abs(exp(P)-d$ref))[,.(set=n,days=.N,mean_ref=mean(ref),M1=mean(V1),M2=mean(V2),M3=mean(V3),M4=mean(V4)),by=.(site,mon)] }
O2 <- rbindlist(out); BM <- rbindlist(bym); fwrite(O2,O("monitor_check_scores.csv")); fwrite(rbindlist(lapply(names(SETS),function(k) as.data.table(SETS[[k]])[,.(set=k,days=.N),by=site])),O("monitor_check_days.csv")); fwrite(BM,O("monitor_check_months.csv")); o <- c(S3,"Mean")
cat("\nCalibration MAE, held-out months, ug/m3\n"); print(dcast(O2[measure=="MAE"],set+model~factor(site,o),value.var="value")[,lapply(.SD,function(x) if(is.numeric(x)) round(x,3) else x)])
for(m in c("MAE","log RMSE")) { cat("\nReduction from M1,",m,", positive = lower error. fixed-model interval; [refitted]\n"); print(dcast(O2[measure==m&model!="M1"][,cell:=sprintf("%+.3f (%+.3f, %+.3f) [%+.3f, %+.3f]",cut_vs_M1,lo,hi,refit_lo,refit_hi)],set+model~factor(site,o),value.var="cell")) }
dd <- function(j,s,v) { g <- function(n,a) a[1+4*v,s]-a[j+4*v,s]; x <- vapply(1:B,function(b) g(1,BO[[1]][[b]])-g(2,BO[[2]][[b]]),0); e <- O2[site==s&model==M4[j]&measure==c("MAE","log RMSE")[v+1]]; sprintf("%+.3f (%+.3f, %+.3f)",e[set==names(SETS)[1]]$cut_vs_M1-e[set==names(SETS)[2]]$cut_vs_M1,q95(x)[1],q95(x)[2]) }
cat("\nGain from size (M2) with the named monitor minus the gain with the median, same days (fixed models)\n"); print(data.table(site=o,MAE=sapply(o,function(s) dd(2,s,0)),logRMSE=sapply(o,function(s) dd(2,s,1))))
cat("\nRubidoux by held-out month, MAE\n"); print(BM[site=="Rubidoux"][,lapply(.SD,function(x) if(is.numeric(x)) round(x,2) else x)])
cat("\nRubidoux: MAE reduction from size when one held-out month is left out of the scoring\n"); for(n in names(SETS)[1:2]) { b <- BM[site=="Rubidoux"&set==n]; print(rbindlist(lapply(c("none",b$mon),function(x) { q <- b[mon!=x]; data.table(set=n,month_dropped=x,days=sum(q$days),M1=round(sum(q$M1*q$days)/sum(q$days),2),M2=round(sum(q$M2*q$days)/sum(q$days),2)) }))) }
cat("\nMonitor readings on the shared Rubidoux days: named / median ratio, 5th 50th 95th percentile\n"); i <- SETS[[1]]$site=="Rubidoux"; print(round(quantile(SETS[[1]]$pa[i]/SETS[[2]]$pa[i],c(.05,.5,.95)),3)); cat("correlation of daily PA:",round(cor(SETS[[1]]$pa[i],SETS[[2]]$pa[i]),4),"\nDONE\n")
