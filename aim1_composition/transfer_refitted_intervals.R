# transfer_refitted_intervals.R
# Intervals for the transfer among the five ASCENT stations in which every resample also refits the calibration.
# The intervals in transfer_gain.csv hold the fitted calibration fixed and resample only the weeks it is scored on.
# Run from the main folder after composition_transfer.R: Rscript aim1_composition/transfer_refitted_intervals.R
# Each resample draws whole weeks with replacement within each station, fits the calibration again without each station in turn, and scores it on that station's drawn weeks.
suppressPackageStartupMessages(library(data.table)); NB <- 2000; O <- "aim1_composition/output/"
D <- fread(paste0(O,"daily_input.csv")); S <- c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville"); stopifnot(setequal(D$site,S))
X1 <- D[,cbind(1,lp,rh,rh^2,tc)]; X3 <- cbind(X1,D$s_so4,D$s_no3); y <- D$ly; ref <- D$ref; site <- D$site; wk <- D$week
fit <- function(X,i,w) qr.coef(qr(X[i,,drop=FALSE]*sqrt(w)),y[i]*sqrt(w))
mae <- function(n,sites) sapply(sites,function(s) {                 # n: how often each day was drawn. Stations weigh the same in every fit
  i <- which(site%in%setdiff(sites,s)&n>0); w <- n[i]/ave(n[i],site[i],FUN=sum); j <- which(site==s&n>0)
  sapply(list(M1=X1,M3=X3),function(X) sum(n[j]*abs(exp(X[j,]%*%fit(X,i,w))-ref[j]))/sum(n[j])) })
sets <- list(`five stations`=S,`without Rubidoux`=S[-1]); one <- rep(1,nrow(D)); E <- lapply(sets,function(s) mae(one,s))
W <- lapply(S,function(s) unique(wk[site==s])); set.seed(1)
B <- replicate(NB,{ n <- numeric(nrow(D)); for(k in seq_along(S)) { t <- table(factor(sample(W[[k]],replace=TRUE),W[[k]])); j <- which(site==S[k]); n[j] <- t[match(wk[j],W[[k]])] }; lapply(sets,function(s) mae(n,s)) },simplify=FALSE)
q <- function(x) unname(quantile(x,c(.025,.975)))
R <- rbindlist(lapply(names(sets),function(a) { s <- sets[[a]]; e <- cbind(E[[a]],`Mean of stations`=rowMeans(E[[a]]))
  b <- simplify2array(lapply(B,function(z) cbind(z[[a]],rowMeans(z[[a]])))); rbindlist(lapply(seq_len(ncol(e)),function(j) { d <- q(b["M3",j,]-b["M1",j,]); m1 <- q(b["M1",j,]); m3 <- q(b["M3",j,])
    data.table(set=a,site=colnames(e)[j],MAE_M1=e[1,j],M1_lo=m1[1],M1_hi=m1[2],MAE_M3=e[2,j],M3_lo=m3[1],M3_hi=m3[2],change=e[2,j]-e[1,j],change_lo=d[1],change_hi=d[2]) })) }))
f <- fread(paste0(O,"transfer_scores.csv"))[set=="Main"]; chk <- function(m,v) max(abs(f[model==m][match(S,site),MAE]-R[set=="five stations"][match(S,site)][[v]]))
stopifnot(chk("+ humidity, temp.","MAE_M1")<1e-9,chk("+ core composition","MAE_M3")<1e-9)      # the point estimates are those of composition_transfer.R
fwrite(R,paste0(O,"transfer_refitted_intervals.csv")); options(width=200); print(R[,lapply(.SD,function(v) if(is.numeric(v)) round(v,3) else v)]); cat(NB,"resamples\n")
