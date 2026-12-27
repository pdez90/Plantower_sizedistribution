# transfer_pairs.R: intervals for the average offset-adjusted RMSE over the site pairs of Table 2a, and the same without one site. No new models.
# Rscript transfer_pairs.R <main pipeline> <London folder> <output folder> [Manchester weather file]
# Weeks are resampled within each site, once per draw, and every pair is refitted. The six sites are fixed, so the intervals do not cover the choice of sites.
s <- readLines("common_model.R"); eval(parse(text=s[1:(grep("^Z <- all_sites",s)-1)])); Z <- all_sites(KAPPA); MAIN <- names(Z)[-(2:3)]
V <- list(volume_weather=c("vol",MET),volume="vol",fig5_weather=c("fig5",MET),fig5="fig5",growth_weather=c("wet5",MET),growth="wet5"); X <- lapply(V,function(v) lapply(Z[MAIN],XX,xs=v)); Y <- lapply(Z[MAIN],`[[`,"y")
shape <- function(I) sapply(names(V),function(v) { b <- Map(function(x,y,i) fit(x[i,,drop=FALSE],y[i]),X[[v]],Y,I); o <- NULL; for(te in MAIN) for(tr in setdiff(MAIN,te)) { e <- X[[v]][[te]][I[[te]],,drop=FALSE]%*%b[[tr]]-Y[[te]][I[[te]]]; o <- c(o,sqrt(mean((e-mean(e))^2))) }; o })
P <- do.call(rbind,lapply(MAIN,function(te) data.table(test=te,train=setdiff(MAIN,te)))); e <- shape(lapply(Y,seq_along)); set.seed(1); B <- replicate(NB1,shape(lapply(Z[MAIN],draw)))
o <- fread(file.path(OUT,"common_transfer.csv")); k <- o[weather==TRUE&model=="Figure 5 model"][P,on=.(train,test)]; stopifnot(max(abs(k$RMSE_shape-e[,"fig5_weather"]))<1e-8)
DIF <- list(c("fig5_weather","fig5"),c("growth","fig5_weather"),c("growth","fig5"),c("volume_weather","volume"),c("growth_weather","growth"))
R <- rbindlist(lapply(c("none",MAIN),function(x) { i <- which(P$test!=x&P$train!=x); m <- colMeans(e[i,]); b <- apply(B[i,,],c(2,3),mean); rbindlist(lapply(DIF,function(d) { z <- b[d[1],]-b[d[2],]; q <- quantile(z,c(.025,.975)); w <- e[i,d[1]]-e[i,d[2]]; data.table(site_left_out=x,pairs=length(i),first=d[1],second=d[2],RMSE_first=m[[d[1]]],RMSE_second=m[[d[2]]],difference=m[[d[1]]]-m[[d[2]]],lo=q[1],hi=q[2],median_difference=median(w),pairs_lower=sum(w<0)) })) }))
print(R[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)]); fwrite(R,file.path(OUT,"common_transfer_pairs.csv"))
cat("by the site that trains (Figure 5 with minus without weather)\n"); print(cbind(P,d=round(e[,"fig5_weather"]-e[,"fig5"],3))[,.(mean=mean(d)),by=train]); print(cbind(P,d=e[,"fig5_weather"]-e[,"fig5"])[,.(mean=round(mean(d),3)),by=test])
