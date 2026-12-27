# same_hours_check.R
# Sensitivity test: does requiring all instruments to be valid in the same hours change the bias or calibration results?
# Same-hours rule: an hour counts only if PurpleAir (median of valid monitors), reference PM2.5, RH, temperature, organics, sulfate, nitrate and size are all valid.
#   A day needs >= 18 such hours, and every daily mean uses only those hours. All other day rules are unchanged.
# Current rule: >= 18 hours for each instrument group, not necessarily the same hours. It is also run on the days that the same-hours rule keeps, so that a change in days is not read as an effect of matching.
# Models M1-M4, held-out months within station. Requested on 2026-12-23, after the main results were known. The current rule stays primary.
# Run: Rscript same_hours_check.R      Writes output/same_hours_* (the sourced data step also rewrites composition_transfer.R's own outputs, unchanged).
HERE1 <- "./aim1_composition"
source(file.path(HERE1,"matched_days.R"))   # m (hourly, valid monitors), R (hourly modeled response), Z (current daily data)
library(parallel); NC <- 14; RNGkind("L'Ecuyer-CMRG"); options(width=200); B <- 4000; BR <- 1000; M4 <- paste0("M",1:4)
ord <- function(d) d[order(factor(site,S3),day)]; C <- ord(copy(Z[site%in%S3])); stopifnot(nrow(C)==533)
## Hourly table, one row per site-hour, with a validity mark for each instrument group
h <- m[site%in%S3,.(pa=median(pa),rh=median(pa_rh,na.rm=TRUE),tc=median(pa_temp_c,na.rm=TRUE),ref=ref_pm25[1],org=org[1],so4=so4[1],no3=no3[1]),by=.(site,hour,day=as.integer(local_std_day))]
sz <- unique(m[site%in%S3&smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0&!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC")),.(site,hour)])
h <- merge(h,merge(sz,R[,.(site,hour,V3h=V3)],by=c("site","hour")),by=c("site","hour"),all.x=TRUE)
h[,`:=`(okB=!is.na(pa)&!is.na(ref)&is.finite(rh)&is.finite(tc),okC=!is.na(org)&!is.na(so4)&!is.na(no3),okS=is.finite(V3h)&V3h>0)][,ok:=okB&okC&okS]
## The same table must reproduce the current daily data
chk <- merge(h[,.(pa2=mean(pa[okB]),ref2=mean(ref[okB]),v2=log(mean(V3h[okS])),nB=sum(okB),nC=sum(okB&okC),nS=sum(okS),nAll=sum(ok)),by=.(site,day)],C[,.(site,day,pa,ref,V3)],by=c("site","day"))
stopifnot(nrow(chk)==533,max(abs(chk$pa2/chk$pa-1))<1e-9,max(abs(chk$ref2/chk$ref-1))<1e-9,max(abs(chk$v2-chk$V3))<1e-9); cat("Hourly table reproduces the current daily values on all 533 days\n")
cat("\nHours valid on every instrument at once, on the 533 days\n"); print(chk[,.(days=.N,median=as.double(median(nAll)),min=min(nAll),n24=sum(nAll==24),n18_23=sum(nAll>=18&nAll<24),n12_17=sum(nAll>=12&nAll<18),below12=sum(nAll<12)),by=site])
cat("\nMedian hours for each group on the 533 days: PurpleAir + reference + weather, composition among those, size\n"); print(chk[,.(base=as.double(median(nB)),composition=as.double(median(nC)),size=as.double(median(nS))),by=site])
## Same-hours daily data
N <- h[ok==TRUE,.(hall=.N,pa=mean(pa),ref=mean(ref),rh=mean(rh)/100,tc=mean(tc),org=mean(org),so4=mean(so4),no3=mean(no3),V3=log(mean(V3h))),by=.(site,day)]
for(v in c("org","so4","no3")) set(N,j=v,value=pmax(N[[v]],0)); N[,nr:=org+so4+no3]; N <- N[hall>=18&pa>=1&ref>=1&nr>.2]
N[,`:=`(s_so4=so4/nr,s_no3=no3/nr,lp=log(pa),ly=log(ref),week=floor((day+3)/7),mon=format(as.Date(day,origin="1970-01-01"),"%Y-%m"))][,lr:=lp-ly]
k <- merge(N[,.(site,day)],C[,.(site,day)],by=c("site","day")); cat("\nDays passing the same-hours rule:",nrow(N),"; also in the current 533:",nrow(k),"\n")
cnt2 <- function(d) d[,.(days=.N,weeks=uniqueN(week),months=uniqueN(mon),min_days_in_month=min(table(mon))),by=site]
S <- list(`current rule, 533 days`=C,`current rule, same-hours days`=ord(merge(C,k,by=c("site","day"))),`same hours`=ord(merge(N,k,by=c("site","day")))); stopifnot(identical(S[[2]][,.(site,day)],S[[3]][,.(site,day)]))
cat("\nDays, weeks and months: current rule\n"); print(cnt2(S[[1]])); cat("Same-hours rule\n"); print(cnt2(S[[3]])); cat("Days lost by station and month\n"); print(dcast(C[!k,on=.(site,day)][,.N,by=.(site,mon)],mon~site,value.var="N",fill=0))
cat("\nHow much the daily values move, same hours against the current rule, on the same days: correlation and median absolute difference\n")
print(rbindlist(lapply(c(PA="pa",ref="ref",lnR="V3",bias="lr",sulfate="s_so4",nitrate="s_no3"),function(v) data.table(site=S[[2]]$site,a=S[[2]][[v]],b=S[[3]][[v]])[,.(r=round(cor(a,b),4),mad=signif(median(abs(a-b)),2)),by=site]),idcol="variable"))
## Models
q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE); fit <- function(x,y) .lm.fit(x,y)$coefficients
pred <- function(d,q,minn=0) { l <- if(q=="bias") d$ly else d$lp; y <- if(q=="bias") d$lr else d$ly; w <- cbind(1,l,d$rh,d$rh^2,d$tc); s <- cbind(d$s_so4,d$s_no3); X <- list(w,cbind(w,d$V3),cbind(w,s),cbind(w,d$V3,s)); P <- matrix(NA_real_,nrow(d),4)
  for(st in S3) { i <- which(d$site==st); for(mo in unique(d$mon[i])) { a <- i[d$mon[i]==mo]; b <- setdiff(i,a); if(uniqueN(d$mon[b])<2||length(b)<=minn) next; for(j in 1:4) P[a,j] <- X[[j]][a,,drop=FALSE]%*%fit(X[[j]][b,],y[b]) } }; P }
sco <- function(d,Pb,Pc,ix) { f <- function(i) { r <- d$lr[i]; o <- !is.na(Pb[i,1]); c(1-colSums((Pb[i[o],,drop=FALSE]-r[o])^2)/sum((r[o]-mean(r[o]))^2),colMeans(abs(exp(Pc[i,,drop=FALSE])-d$ref[i]),na.rm=TRUE)) }; a <- vapply(ix,f,numeric(8)); cbind(a,Mean=rowMeans(a)) }   # rows 1-4 bias R2, 5-8 calibration MAE
ixf <- function(d) lapply(setNames(S3,S3),function(s) which(d$site==s)); o <- c(S3,"Mean"); g <- function(a,mm,j,s) if(mm==1) a[j,s]-a[1,s] else a[5,s]-a[4+j,s]   # gain over M1, positive = better
E <- list(); BO <- list(); RF <- list()
for(n in names(S)) { d <- S[[n]]; Pb <- pred(d,"bias"); Pc <- pred(d,"cal"); if(anyNA(Pc)) cat("days without a prediction,",n,":",sum(is.na(Pc[,1])),"\n"); ix <- ixf(d); wk <- lapply(ix,function(i) split(i,d$week[i])); set.seed(11)
  dr <- lapply(1:B,function(b) lapply(wk,function(w) unlist(w[sample.int(length(w),replace=TRUE)],use.names=FALSE)))   # the two sets with the same days get the same draws
  E[[n]] <- sco(d,Pb,Pc,ix); BO[[n]] <- mclapply(dr,function(j) sco(d,Pb,Pc,j),mc.cores=NC)
  RF[[n]] <- mclapply(dr[1:BR],function(j) { z <- d[unlist(j,use.names=FALSE)]; Pq <- pred(z,"cal",12); sco(z,Pq,Pq,ixf(z)) },mc.cores=NC) }   # only the MAE rows of RF are used
out <- list(); for(n in names(S)) for(s in o) for(j in 1:4) for(mm in 1:2) { F <- q95(vapply(BO[[n]],g,0,mm,j,s)); Rr <- if(mm==2) q95(vapply(RF[[n]],g,0,2,j,s)) else c(NA,NA); out[[length(out)+1]] <- data.table(set=n,site=s,model=M4[j],measure=c("bias R2","calibration MAE")[mm],value=E[[n]][j+4*(mm-1),s],gain_vs_M1=g(E[[n]],mm,j,s),lo=F[1],hi=F[2],refit_lo=Rr[1],refit_hi=Rr[2]) }
A <- rbindlist(out); fwrite(A,O("same_hours_scores.csv")); fwrite(chk[,.(site,day,nB,nC,nS,nAll)],O("same_hours_counts.csv")); fs <- function(x) factor(x,names(S))
D <- rbindlist(lapply(1:2,function(mm) rbindlist(lapply(2:4,function(j) rbindlist(lapply(o,function(s) { x <- vapply(1:B,function(b) g(BO[[3]][[b]],mm,j,s)-g(BO[[2]][[b]],mm,j,s),0); data.table(measure=c("bias R2","calibration MAE")[mm],model=M4[j],site=s,change=g(E[[3]],mm,j,s)-g(E[[2]],mm,j,s),lo=q95(x)[1],hi=q95(x)[2]) }))))))
fwrite(D,O("same_hours_change.csv"))
for(mm in unique(A$measure)) { cat("\n",mm,", held-out months\n"); print(dcast(A[measure==mm][,x:=round(value,3)],fs(set)+model~factor(site,o),value.var="x")); cat("\n Gain over M1 (positive = better), fixed-model interval",if(mm!="bias R2") "[refitted]","\n")
  print(dcast(A[measure==mm&model!="M1"][,x:=paste0(sprintf("%+.3f (%+.3f, %+.3f)",gain_vs_M1,lo,hi),if(mm!="bias R2") sprintf(" [%+.3f, %+.3f]",refit_lo,refit_hi) else "")],fs(set)+model~factor(site,o),value.var="x"))
  cat("\n Effect of matching: gain with the same hours minus gain with the current rule, same days, paired (positive = matching helps)\n"); print(dcast(D[measure==mm][,x:=sprintf("%+.3f (%+.3f, %+.3f)",change,lo,hi)],model~factor(site,o),value.var="x")) }
cat("\nDONE\n")
