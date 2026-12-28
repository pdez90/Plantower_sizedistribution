# nested_refitted_intervals.R
# Intervals for models M1 to M4 at the three ASCENT stations in which every resample also refits the models. Months are left out in turn.
# Two outcomes: the share of the variation in ln(PurpleAir/reference) that is explained (bias R2), and the error of the calibrated PM2.5 (MAE).
# paper_followups.R gives the changes from M1 with both kinds of interval, fitted models held fixed and refitted, for months and for stations excluded.
# Run from the main folder after connect_size_composition.R: Rscript aim1_composition/nested_refitted_intervals.R
# Each resample draws whole weeks with replacement within each station. Every model is then fitted again without each month in turn and scored on that month's drawn days.
suppressPackageStartupMessages(library(data.table)); NB <- 2000; O <- "aim1_composition/output/"; S <- c("Rubidoux","LookRock","SouthDeKalb"); M <- paste0("M",1:4)
D <- fread(paste0(O,"connect_days.csv"))[site%in%S][order(match(site,S),day)]; stopifnot(!anyNA(D[,.(lp,ly,rh,tc,V3,s_so4,s_no3)])); D[,mon:=format(as.Date(day,origin="1970-01-01"),"%Y-%m")]; lr <- D$lp-D$ly
X <- function(l) { W <- cbind(1,l,D$rh,D$rh^2,D$tc); C <- cbind(D$s_so4,D$s_no3); list(M1=W,M2=cbind(W,D$V3),M3=cbind(W,C),M4=cbind(W,D$V3,C)) }
XB <- X(D$ly); XC <- X(D$lp)                                       # bias: given the reference PM2.5; calibration: given the PurpleAir PM2.5
one <- function(i) { mo <- D$mon[i]; y <- lr[i]; z <- D$ly[i]; f <- function(X,y) { p <- rep(NA_real_,length(i)); for(m in unique(mo)) { a <- mo==m; if(sum(!a)>12) p[a] <- X[a,,drop=FALSE]%*%.lm.fit(X[!a,,drop=FALSE],y[!a])$coefficients }; p }
  sapply(M,function(k) { b <- f(XB[[k]][i,],y); cc <- f(XC[[k]][i,],z); ok <- !is.na(b); c(R2=1-sum((y-b)[ok]^2)/sum((y[ok]-mean(y[ok]))^2),MAE=mean(abs(exp(cc)-exp(z)),na.rm=TRUE)) }) }
all3 <- function(ix) { a <- simplify2array(lapply(ix,one)); abind <- array(c(a,rowMeans(a,dims=2)),c(2,4,4),list(c("R2","MAE"),M,c(S,"Mean"))); abind }
IX <- lapply(S,function(s) which(D$site==s)); G <- lapply(IX,function(i) split(i,D$week[i])); e <- all3(IX); set.seed(1)
B <- replicate(NB,all3(lapply(G,function(g) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE)))); q <- function(x) quantile(x,c(.025,.975),names=FALSE)
R <- rbindlist(lapply(c("R2","MAE"),function(v) rbindlist(lapply(c(S,"Mean"),function(s) rbindlist(lapply(M,function(k) { a <- q(B[v,k,s,]); d <- q(B[v,k,s,]-B[v,"M1",s,]); data.table(measure=v,site=s,model=k,value=e[v,k,s],value_lo=a[1],value_hi=a[2],change_from_M1=e[v,k,s]-e[v,"M1",s],change_lo=d[1],change_hi=d[2]) }))))))
f <- fread(paste0(O,"fu_C_paired_intervals.csv"))[test=="Months held out"]; f[,model:=c("+ size"="M2","+ composition"="M3","+ both"="M4")[added]]; k <- merge(R,f[,.(measure,site,model,with_added,weather_alone)],by=c("measure","site","model")); stopifnot(nrow(k)==24,k[,max(abs(value-with_added))]<1e-9)   # the point estimates are those of paper_followups.R
fwrite(R,paste0(O,"nested_refitted_intervals.csv")); options(width=200); print(R[,lapply(.SD,function(v) if(is.numeric(v)) round(v,3) else v)]); cat(NB,"resamples\n")
