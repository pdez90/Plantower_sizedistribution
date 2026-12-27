# calib_harness.R   Loads the matched days and scores any added predictor in the same held-out tests as paper_followups.R.
# Sourced by crustal_elements.R and extrapolation_calibration.R. ascent_purpleair is only read.
#   Explain    log(PurpleAir/reference) ~ log(reference) + RH + RH^2 + T [+ added]
#   Calibrate  log(reference) ~ log(PurpleAir) + RH + RH^2 + T [+ added]
# Held-out months within a site; held-out sites with the other sites weighted equally. Intervals resample whole weeks within sites.
HERE1 <- "./aim1_composition"
invisible(capture.output(source(file.path(HERE1,"matched_days.R"))))
library(parallel); NC <- 14; RNGkind("L'Ecuyer-CMRG"); set.seed(11); options(width=200)
LB <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",Mean="Mean of three"); TE <- c("Months held out","Site held out")
q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE)
wls <- function(x,y,w=NULL) { if(!is.null(w)) { x <- x*w; y <- y*w }; f <- .lm.fit(x,y); if(f$rank<ncol(x)) rep(NA_real_,ncol(x)) else f$coefficients }
# held-out predictions for one design; NA where fewer than 12 training days are left
held <- function(X,y,d,test) { p <- rep(NA_real_,nrow(d)); for(s in unique(d$site)) { i <- which(d$site==s)
  if(test==TE[1]) for(m in unique(d$mon[i])) { te <- i[d$mon[i]==m]; tr <- setdiff(i,te); if(length(tr)>12) p[te] <- X[te,,drop=FALSE]%*%wls(X[tr,,drop=FALSE],y[tr]) }
  else { tr <- which(d$site!=s); n <- table(d$site[tr]); p[i] <- X[i,,drop=FALSE]%*%wls(X[tr,,drop=FALSE],y[tr],sqrt(1/as.vector(n[d$site[tr]]))) } }; p }
# add: named list of column vectors, e.g. list(size="V3",dust="ldust"); the first model is always weather alone
score_sets <- function(d,add,B=2000,BR=500,label="") { d <- copy(d)[order(site,day)]; mods <- c(list(weather=character(0)),add); st <- unique(d$site); wk <- lapply(setNames(st,st),function(s) split(which(d$site==s),d$week[d$site==s]))
  draw <- function() unlist(lapply(wk,function(w) unlist(w[sample(length(w),replace=TRUE)],use.names=FALSE)),use.names=FALSE)
  des <- function(d,q,a) do.call(cbind,c(list(rep(1,nrow(d)),if(q=="Explain") d$ly else d$lp,d$rh,d$rh^2,d$tc),lapply(a,function(v) d[[v]])))
  met <- function(E,d,q) { s <- if(q=="Explain") 1-colsum(E^2,d$site)/as.vector(tapply(d$lr,d$site,function(v) sum((v-mean(v))^2))[st]) else colsum(abs(exp(d$ly-E)-d$ref),d$site)/as.vector(table(d$site)[st]); rbind(s,Mean=colMeans(s)) }
  colsum <- function(M,g) { r <- rowsum(M,g); r[st,,drop=FALSE] }
  err <- function(d,q,t) sapply(mods,function(a) { y <- if(q=="Explain") d$lr else d$ly; e <- held(des(d,q,a),y,d,t)-y; if(q=="Explain") e else -e })
  out <- list(); for(q in c("Explain","Calibrate")) for(t in TE) { E <- err(d,q,t); stopifnot(!anyNA(E)); M <- met(E,d,q); sg <- if(q=="Explain") 1 else -1
    bs <- mclapply(seq_len(B),function(b) { i <- draw(); met(E[i,],d[i],q) },mc.cores=NC)
    rf <- if(q=="Calibrate") mclapply(seq_len(BR),function(b) { x <- d[draw()]; e <- err(x,q,t); k <- complete.cases(e); met(e[k,],x[k],q) },mc.cores=NC)
    prs <- c(lapply(names(add),function(b) c("weather",b)),if(length(add)>1) lapply(names(add)[-1],function(b) c(names(add)[1],b)))
    for(p in prs) for(s in rownames(M)) { g <- function(z) sg*(z[s,p[2]]-z[s,p[1]]); v <- vapply(bs,g,0); r <- if(length(rf)) q95(vapply(rf,g,0)) else c(NA,NA)
      out[[length(out)+1]] <- data.table(set=label,question=q,test=t,measure=if(q=="Explain") "R2" else "MAE",site=s,from=p[1],to=p[2],days=if(s=="Mean") nrow(d) else sum(d$site==s),base=M[s,p[1]],with=M[s,p[2]],change=g(M),lo=q95(v)[1],hi=q95(v)[2],refit_lo=r[1],refit_hi=r[2]) } }
  rbindlist(out) }
show_sets <- function(R) { for(q in c("Explain","Calibrate")) { cat("\n",R$set[1],"|",q,if(q=="Explain") "| change in predictive R2 (95%)" else "| cut in MAE, ug/m3 (95%, models fixed) [95%, refitted]","\n")
  print(dcast(R[question==q][,cell:=if(q=="Explain") sprintf("%+.2f (%+.2f, %+.2f)",change,lo,hi) else sprintf("%+.3f (%+.3f, %+.3f) [%+.3f, %+.3f]",change,lo,hi,refit_lo,refit_hi)],factor(test,TE)+factor(paste(to,"vs",from),unique(paste(to,"vs",from)))~factor(site,names(LB)),value.var="cell"),nrows=60) } }
