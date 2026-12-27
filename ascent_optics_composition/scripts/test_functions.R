# test_functions.R: held-out scores and week resampling shared by 05 and 06.
fitp <- function(Xm,y,tr,te,w=NULL) { a <- Xm[tr,,drop=FALSE]; b <- y[tr]; if(!is.null(w)) { a <- a*w; b <- b*w }; f <- .lm.fit(a,b); if(f$rank<ncol(a)) rep(NA_real_,length(te)) else Xm[te,,drop=FALSE]%*%f$coefficients }
metrics <- function(d,keys,sites=S3,stations=TRUE) { ln <- log(as.matrix(d[,keys,with=FALSE])); raw <- as.matrix(d[,keys,with=FALSE]); bE <- cbind(1,d$ly,d$rh,d$rh^2,d$tc); bC <- cbind(1,d$lp,d$rh,d$rh^2,d$tc); IX <- lapply(sites,function(s) which(d$site==s)); out <- list()
  mo <- lapply(IX,function(i) { t <- split(i,d$mon[i]); lapply(t,function(te) list(te=te,tr=setdiff(i,te))) })
  for(k in c("baseline",keys)) { z <- if(k=="baseline") NULL else ln[,k]; XE <- cbind(bE,z); XC <- cbind(bC,z)
    v <- sapply(seq_along(sites),function(s) { i <- IX[[s]]; pe <- pc <- numeric(nrow(d)); for(f in mo[[s]]) { pe[f$te] <- fitp(XE,d$lr,f$tr,f$te); pc[f$te] <- fitp(XC,d$ly,f$tr,f$te) }; sst <- sum((d$lr[i]-mean(d$lr[i]))^2)
      r <- c(R2_months=1-sum((pe[i]-d$lr[i])^2)/sst,MAE_months=mean(abs(exp(pc[i])-d$ref[i])))
      if(k!="baseline") { q <- .lm.fit(bE[i,],z[i])$residuals; sl <- sum(q*.lm.fit(bE[i,],d$lp[i])$residuals)/sum(q^2); r <- c(r,R2_ratio=cor(d$ratio[i],raw[i,k])^2,slope=sl,sd_lnR=sd(z[i]),sd_lnR_adj=sqrt(sum(q^2)/(length(i)-5)),cor_RH=cor(z[i],d$rh[i])) } else r <- c(r,R2_ratio=NA,slope=NA,sd_lnR=NA,sd_lnR_adj=NA,cor_RH=NA)
      if(stations) { tr <- setdiff(seq_len(nrow(d)),i); n <- table(d$site[tr]); w <- sqrt(1/as.vector(n[d$site[tr]])); e <- fitp(XE,d$lr,tr,i,w); g <- fitp(XC,d$ly,tr,i,w); r <- c(r,R2_stations=1-sum((e-d$lr[i])^2)/sst,MAE_stations=mean(abs(exp(g)-d$ref[i]))) }; r })
    out[[k]] <- cbind(v,rowMeans(v)) }
  a <- array(unlist(out),c(nrow(out[[1]]),length(sites)+1,length(out)),list(rownames(out[[1]]),c(sites,"Mean"),names(out))); a }
draws <- function(d,B,seed,sites=S3) { set.seed(seed); wk <- lapply(sites,function(s) { i <- which(d$site==s); split(i,d$week[i]) }); lapply(seq_len(B),function(b) unlist(lapply(wk,function(w) unlist(w[sample.int(length(w),replace=TRUE)],use.names=FALSE)))) }
