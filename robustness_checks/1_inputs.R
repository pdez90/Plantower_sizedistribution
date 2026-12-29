# 1_inputs.R  Daily tables of every sample, rebuilt from the results of the earlier stages. Stops if days or published values differ.
source("functions.R"); here <- getwd(); A <- list(); rd <- function(f) fread(file.path(REPO,f))
C <- rd("aim1_composition/output/connect_days.csv"); for(s in S3) A[[s]] <- prep(C[site==s,.(day,pa,ref,rh,temp=tc,sulf=s_so4,nitr=s_no3,lR=V3)])
D5 <- rd("aim1_composition/output/daily_input.csv"); five <- lapply(setNames(S5,S5),function(s) prep(D5[site==s,.(day,pa,ref,rh,temp=tc,sulf=s_so4,nitr=s_no3,lR=NA_real_)]))
# UK samples: the objects of steps 3 and 4 of the London scripts, evaluated without writing anything
setwd(file.path(REPO,"london")); k <- new.env(); k$fwrite <- function(...) invisible(NULL); k$MANCHESTER <- "../manchester"; s3 <- readLines("3_london_test.R"); s4 <- readLines("4_london_composition_calibration.R")
i1 <- grep("== 4. Main test",s3,fixed=TRUE)[1]; i2 <- grep("^MA<-fread",s3); i3 <- grep("^S1<-gz",s3); i4 <- grep("^M4d<-",s4); sink(nullfile()); for(e in list(s3[1:(i1-1)],s3[i2:i3],s4[1:i4])) eval(parse(text=e),k); sink(); setwd(here)
uk <- function(z) prep(z[,.(day=as.integer(day),pa,ref,rh,temp,sulf,nitr,lR=log(R_fig5))]); A$London <- uk(k$L4); A$Manchester441 <- uk(k$M4d)
M <- rd("manchester/manchester_calibration_days.csv")[nRs>=18]; A$Manchester569 <- prep(M[,.(day=as.integer(as.IDate(day)),pa,ref,rh,temp,sulf,nitr,lR=log(Rs))])
hour <- copy(k$MA)[,.(time,pa=pa_med,ref,rh_pa=rh,temp_pa=temp,rh_out=orh,temp_out=otemp)]
stopifnot(sapply(A,nrow)==c(161,159,213,417,441,569),sapply(five,nrow)==c(217,231,343,111,274))
# published point estimates
pub <- function(d) { F <- folds(d); o <- rep(1,nrow(d)); sapply(MODELS,function(m) { b <- oof(desm(d,"lref",TERMS[[m]]),d$B,F,o); cc <- oof(desm(d,"lpa",TERMS[[m]]),d$lref,F,o); c(R2=1-sum((d$B-b)^2)/sum((d$B-mean(d$B))^2),MAE=mean(abs(exp(cc)-d$ref))) }) }
P <- lapply(A,pub); n <- rd("aim1_composition/output/nested_refitted_intervals.csv"); w <- rd("london/london_composition_models.csv"); q <- rd("manchester/manchester_calibration_refitted.csv")[version=="1. SMPS sizes, FIDAS reference (main)"]
dif <- c(sapply(S3,function(s) max(abs(P[[s]]["R2",]-n[measure=="R2"&site==s]$value),abs(P[[s]]["MAE",]-n[measure=="MAE"&site==s]$value))),
  London=w[case=="London, main",max(abs(P$London["R2",]-R2_bias),abs(P$London["MAE",]-MAE))],Manchester441=w[case=="Manchester, same terms",max(abs(P$Manchester441["R2",]-R2_bias),abs(P$Manchester441["MAE",]-MAE))],
  Manchester569=max(abs(P$Manchester569["R2",]-q[measure=="R2_bias"]$value),abs(P$Manchester569["MAE",]-q[measure=="MAE_calibration"]$value)))
cat("largest difference from the published values\n"); print(signif(dif,2)); stopifnot(dif[1:5]<1e-6,dif[6]<5e-6)
dir.create(dirname(INPUTS),FALSE); saveRDS(list(A=A,five=five,hour=hour,L=k$L4,M=k$M4d),INPUTS); print(sapply(A,function(d) c(days=nrow(d),weeks=uniqueN(d$wk),months=uniqueN(d$mon))))
