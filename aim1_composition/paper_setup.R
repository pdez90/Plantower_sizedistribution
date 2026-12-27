# paper_setup.R   Shared by paper_followups.R, paper_followups_V1.R, paper_figures.R and paper_sim_sensitivity.R: matched days, folds, errs() and score().
if(!exists("VERSION")) VERSION <- "V3"   # size response: V3 = Figure 5 version (main), V1 = Equation 16
HERE1 <- "./aim1_composition"
source(file.path(HERE1,"matched_days.R"))   # gives Z (all five sites), H$scatter, eff_table1, det_fig5, S3, O(), r2()
if(VERSION=="V1") Z[,V3:=V1]   # sensitivity: Eq. 16 response (V1) used as truth and as predictor everywhere below
library(parallel); NC <- 14; RNGkind("L'Ecuyer-CMRG"); set.seed(3); options(width=200)
MODS <- c("Weather","+ size","+ composition","+ both"); LB <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",Mean="Mean of three")
D <- copy(Z[site%in%S3])[order(factor(site,S3),day)]; N <- nrow(D); IX <- lapply(setNames(S3,S3),function(s) which(D$site==s))
q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE); fit <- function(x,y) .lm.fit(x,y)$coefficients
FOLD <- unlist(lapply(S3,function(s) lapply(unique(D$mon[IX[[s]]]),function(m) list(te=IX[[s]][D$mon[IX[[s]]]==m],tr=IX[[s]][D$mon[IX[[s]]]!=m]))),recursive=FALSE)
SITEF <- lapply(S3,function(s) { tr <- setdiff(seq_len(N),IX[[s]]); list(te=IX[[s]],tr=tr,w=sqrt(1/as.vector(table(D$site[tr])[D$site[tr]]))) })
TE <- c("Months held out","Site held out")
mats <- function(l,V,S,d=D) { W <- cbind(1,l,d$rh,d$rh^2,d$tc); list(W,cbind(W,V),cbind(W,S),cbind(W,V,S)) }
# errors of log ratio for both questions, both tests, four models: list[question][[test]] = N x 4
errs <- function(lp,ly,V,S) { lr <- lp-ly; out <- list()
  for(q in c("Explain","Calibrate")) { X <- mats(if(q=="Explain") ly else lp,V,S); y <- if(q=="Explain") lr else ly
    pm <- ps <- matrix(NA_real_,N,4); for(k in 1:4) { x <- X[[k]]
      for(f in FOLD) pm[f$te,k] <- x[f$te,,drop=FALSE]%*%fit(x[f$tr,],y[f$tr])
      for(f in SITEF) ps[f$te,k] <- x[f$te,]%*%fit(x[f$tr,]*f$w,y[f$tr]*f$w) }
    s <- if(q=="Explain") 1 else -1; out[[q]] <- setNames(list(s*(pm-y),s*(ps-y)),TE) }; out }
score <- function(E,lp,ly,ix=IX) { lr <- lp-ly; r <- list()          # change from weather alone, positive = helps, per site and mean
  for(q in names(E)) for(t in TE) { M <- E[[q]][[t]]
    a <- sapply(ix,function(i) { m <- M[i,,drop=FALSE]; rl <- sqrt(colMeans(m^2)); r2 <- 1-colSums(m^2)/sum((lr[i]-mean(lr[i]))^2); ma <- if(q=="Calibrate") colMeans(abs(exp(ly[i]-m)-exp(ly[i]))) else rep(NA_real_,4); c(rl,r2,ma) }); a <- cbind(a,Mean=rowMeans(a)); r[[paste(q,t,sep="|")]] <- a }
  r }
OBS <- errs(D$lp,D$ly,D$V3,cbind(D$s_so4,D$s_no3)); SC <- score(OBS,D$lp,D$ly)

