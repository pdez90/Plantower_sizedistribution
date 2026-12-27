# smps_correction_check.R
# Sensitivity test: do corrected SMPS diameters (Yang et al. preprint) change the bias models, the calibration models or the coefficient decomposition?
# Same 533 station-days, held-out months, models and resampled weeks for every version. The original sizes stay the primary analysis.
# Written after the main results were known and before any corrected value was seen here. Requested on 2026-12-23.
# Run: Rscript smps_correction_check.R <csv with site, day, R_original, R_...>     Writes aim1_composition/output/smps_correction_* only.
suppressPackageStartupMessages({library(data.table); library(parallel)}); options(width=220); RNGkind("L'Ecuyer-CMRG")
HERE <- "./aim1_composition"; O <- function(f) file.path(HERE,"output",f); NC <- 14; B <- 4000; BR <- 1000
S3 <- c("Rubidoux","LookRock","SouthDeKalb"); D <- fread(O("connect_days.csv"),colClasses=c(mon="character")); D[,day:=as.integer(day)]
N <- fread(commandArgs(TRUE)[1]); N[,day:=as.integer(day)]; VN <- grep("^R_",names(N),value=TRUE); stopifnot("R_original"%in%VN,!anyDuplicated(N,by=c("site","day")))
D <- merge(D,N[,c("site","day",VN),with=FALSE],by=c("site","day"),all.x=TRUE)[order(factor(site,S3),day)]; stopifnot(nrow(D)==533)
cat("Days missing, per version:\n"); print(D[,lapply(.SD,function(x) sum(!is.finite(x)|x<=0)),by=site,.SDcols=VN])
cat("Largest relative difference of R_original from the R used in the paper:",signif(max(abs(D$R_original/exp(D$V3)-1)),3),"\n"); stopifnot(max(abs(D$R_original/exp(D$V3)-1))<1e-4)
D <- D[complete.cases(D[,..VN])]; cat("Days used:",nrow(D),"\n"); V <- lapply(setNames(VN,VN),function(v) log(D[[v]]))
cat("\nWhat the correction does to R: median R, SD of ln(R), and correlation of ln(R) with the original, by station\n")
print(rbindlist(lapply(VN,function(v) D[,.(version=v,median_R=round(median(get(v)),2),sd_ln=round(sd(log(get(v))),3),r_original=round(cor(log(get(v)),log(R_original)),3),r_lnPM=round(cor(log(get(v)),ly),2)),by=site])))
q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE); fit <- function(x,y) .lm.fit(x,y)$coefficients
pred <- function(d,v,q,m=0) { l <- if(q=="bias") d$ly else d$lp; y <- if(q=="bias") d$lr else d$ly; w <- cbind(1,l,d$rh,d$rh^2,d$tc); s <- cbind(d$s_so4,d$s_no3); X <- list(w,cbind(w,v),cbind(w,s),cbind(w,v,s)); P <- matrix(NA_real_,nrow(d),4)
  for(st in S3) { i <- which(d$site==st); for(mo in unique(d$mon[i])) { a <- i[d$mon[i]==mo]; b <- setdiff(i,a); if(uniqueN(d$mon[b])<2||length(b)<=m) next; for(k in 1:4) P[a,k] <- X[[k]][a,,drop=FALSE]%*%fit(X[[k]][b,],y[b]) } }; P }
r2 <- function(d,P,ix) { a <- sapply(ix,function(i) 1-colSums((P[i,,drop=FALSE]-d$lr[i])^2)/sum((d$lr[i]-mean(d$lr[i]))^2)); cbind(a,Mean=rowMeans(a)) }
mae <- function(d,P,ix) { a <- sapply(ix,function(i) colMeans(abs(exp(P[i,,drop=FALSE])-d$ref[i]),na.rm=TRUE)); cbind(a,Mean=rowMeans(a)) }
ixf <- function(d) lapply(setNames(S3,S3),function(s) which(d$site==s)); IX <- ixf(D); WK <- lapply(IX,function(i) split(i,D$week[i])); set.seed(7)
DR <- lapply(1:B,function(b) lapply(WK,function(w) unlist(w[sample.int(length(w),replace=TRUE)],use.names=FALSE)))
dec <- function(i,v) { w <- cbind(1,D$rh[i],D$rh[i]^2,D$tc[i]); x1 <- cbind(w,D$ly[i],v[i]); x2 <- cbind(w,v[i]); b <- fit(x1,D$lp[i]); k <- fit(x2,D$ly[i]); se <- sum((D$lp[i]-x1%*%b)^2); su <- sum((D$ly[i]-x2%*%k)^2); den <- b[5]^2*su+se; s <- -b[5]*b[6]*su/den; a <- k[5]*se/den; f <- fit(cbind(w,D$lp[i],v[i]),D$ly[i])[6]; stopifnot(abs(s+a-f)<1e-6); c(sensor=s,association=a,sum=f) }
E <- list(); RF <- list(); DC <- list(); BD <- list()
for(n in VN) { v <- V[[n]]; Pb <- pred(D,v,"bias"); Pc <- pred(D,v,"cal"); E[[n]] <- list(e=list(r2(D,Pb,IX),mae(D,Pc,IX)),b=mclapply(DR,function(j) list(r2(D,Pb,j),mae(D,Pc,j)),mc.cores=NC))
  RF[[n]] <- mclapply(DR[1:BR],function(j) { u <- unlist(j,use.names=FALSE); z <- D[u]; mae(z,pred(z,v[u],"cal",12),ixf(z)) },mc.cores=NC)
  DC[[n]] <- sapply(IX,dec,v=v); BD[[n]] <- mclapply(DR,function(j) sapply(j,dec,v=v),mc.cores=NC) }
o <- c(S3,"Mean"); M4 <- paste0("M",1:4); out <- list()
for(n in VN) for(s in o) for(k in 1:4) for(m in 1:2) { sg <- c(1,-1)[m]; g <- function(z) sg*(z[[m]][k,s]-z[[m]][1,s]); h <- function(b) sg*(E[[n]]$b[[b]][[m]][k,s]-E$R_original$b[[b]][[m]][k,s]); F <- q95(vapply(E[[n]]$b,g,0)); H <- q95(vapply(1:B,h,0)); R <- if(m==2) q95(vapply(RF[[n]],function(a) a[1,s]-a[k,s],0)) else c(NA,NA)
  out[[length(out)+1]] <- data.table(version=n,site=s,model=M4[k],measure=c("R2","MAE")[m],value=E[[n]]$e[[m]][k,s],gain_vs_M1=g(E[[n]]$e),lo=F[1],hi=F[2],refit_lo=R[1],refit_hi=R[2],better_than_original=sg*(E[[n]]$e[[m]][k,s]-E$R_original$e[[m]][k,s]),d_lo=H[1],d_hi=H[2]) }
A <- rbindlist(out); fwrite(A,O("smps_correction_scores.csv")); fv <- function(x) factor(x,VN)
for(m in c("R2","MAE")) { cat("\n",c(R2="Measurement bias: predictive R2",MAE="Calibration: MAE, ug/m3")[[m]],", held-out months\n"); print(dcast(A[measure==m][,x:=round(value,3)],fv(version)+model~factor(site,o),value.var="x"))
  cat("\n Gain from M1 (positive = better), 95% fixed-model",if(m=="MAE") "[refitted]","\n"); print(dcast(A[measure==m&model!="M1"][,x:=paste0(sprintf("%+.3f (%+.3f, %+.3f)",gain_vs_M1,lo,hi),if(m=="MAE") sprintf(" [%+.3f, %+.3f]",refit_lo,refit_hi) else "")],fv(version)+model~factor(site,o),value.var="x"))
  cat("\n Corrected minus original sizes, same model (positive = correction better), paired\n"); print(dcast(A[measure==m&model%in%c("M2","M4")&version!="R_original"][,x:=sprintf("%+.3f (%+.3f, %+.3f)",better_than_original,d_lo,d_hi)],fv(version)+model~factor(site,o),value.var="x")) }
C <- rbindlist(lapply(VN,function(n) rbindlist(lapply(S3,function(s) rbindlist(lapply(c("sensor","association","sum"),function(p) { x <- q95(vapply(BD[[n]],function(z) z[p,s],0)); y <- q95(vapply(1:B,function(b) BD[[n]][[b]][p,s]-BD$R_original[[b]][p,s],0)); data.table(version=n,site=s,part=p,est=DC[[n]][p,s],lo=x[1],hi=x[2],change=DC[[n]][p,s]-DC$R_original[p,s],c_lo=y[1],c_hi=y[2]) }))))))
fwrite(C,O("smps_correction_decomposition.csv")); cat("\nCoefficient decomposition, 95% interval with refitting\n"); print(dcast(C[,x:=sprintf("%+.2f (%+.2f, %+.2f)",est,lo,hi)],fv(version)+factor(part,unique(part))~factor(site,S3),value.var="x"))
cat("\nChange from the original sizes, paired\n"); print(dcast(C[version!="R_original"][,x:=sprintf("%+.2f (%+.2f, %+.2f)",change,c_lo,c_hi)],fv(version)+factor(part,unique(part))~factor(site,S3),value.var="x")); cat("\nDONE\n")
