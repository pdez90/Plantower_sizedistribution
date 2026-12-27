# flexible_models_setup.R   Shared by flexible_models_check.R and baseline_comparisons.R: data, model list, functions and scores.
HERE1 <- "./aim1_composition"
source(file.path(HERE1,"matched_days.R"))   # Z: matched daily data; main: five-station composition days; loso()
library(parallel); suppressPackageStartupMessages(library(mgcv)); NC <- 14; RNGkind("L'Ecuyer-CMRG"); options(width=220); B <- 4000; BR <- 500; MINREF <- 40; t0 <- Sys.time()
TY <- c("Linear","RH interactions","GAM","Nonlinear"); M4 <- paste0("M",1:4); AE <- list(M1=character(),M2="V3",M3=c("s_so4","s_no3"),M4=c("V3","s_so4","s_no3"))
source(file.path(HERE1,"flexible_models_functions.R"))
C <- copy(Z[site%in%S3])[order(factor(site,S3),day)]; stopifnot(nrow(C)==533,!anyNA(C[,.(lp,ly,lr,rh,tc,V3,s_so4,s_no3)]))
G5 <- copy(main)[order(factor(site,SITES),day)][,mon:=format(as.Date(day,origin="1970-01-01"),"%Y-%m")]
mae <- function(d,P,ix) { a <- vapply(ix,function(i) colMeans(abs(exp(P[i,,drop=FALSE])-d$ref[i]),na.rm=TRUE),numeric(ncol(P))); cbind(a,Mean=rowMeans(a)) }
rsq <- function(d,P,ix) { a <- vapply(ix,function(i) { r <- d$lr[i]; 1-colSums((P[i,,drop=FALSE]-r)^2)/sum((r-mean(r))^2) },numeric(ncol(P))); cbind(a,Mean=rowMeans(a)) }
ok <- function(r,n) { bad <- vapply(r,function(x) is.null(x)||inherits(x,"try-error"),NA); if(any(bad)) cat("   ",n,": refits that failed and were left out:",sum(bad),"of",length(r),"\n"); r[!bad] }
tag <- function(ty,m) paste(ty,m,sep="|"); say <- function(...) cat(sprintf("[%4.1f min] ",as.numeric(difftime(Sys.time(),t0,units="mins"))),...,"\n")

