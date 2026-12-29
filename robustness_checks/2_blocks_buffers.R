# 2_blocks_buffers.R  Check C: longer blocks and time buffers. Plan: plan.md
source("functions.R"); I <- readRDS(INPUTS); A <- I$A
blk <- function(d,b) switch(b,`1 week`=d$wk,`2 weeks`=d$wk%/%2L,`4 weeks`=d$wk%/%4L,`calendar month`=match(d$mon,unique(d$mon)))
stat <- function(d,XB,XC,F,k) { s <- sum(k); mB <- sum(k*d$B)/s; sst <- sum(k*(d$B-mB)^2); sapply(MODELS,function(m) { b <- oof(XB[[m]],d$B,F,k); cc <- exp(oof(XC[[m]],d$lref,F,k)); u <- k>0&!is.na(b); c(1-sum(k[u]*(d$B-b)[u]^2)/sst,sum(k[u]*abs(cc-d$ref)[u])/sum(k[u])) }) }
one <- function(n,b,buf) { d <- A[[n]]; XB <- lapply(TERMS,function(t) desm(d,"lref",t)); XC <- lapply(TERMS,function(t) desm(d,"lpa",t)); F <- folds(d,buf); g <- blk(d,b); dr <- draw(g); set.seed(SEED)
  list(e=stat(d,XB,XC,F,rep(1,nrow(d))),b=vapply(seq_len(NB),function(i) stat(d,XB,XC,F,dr()),matrix(0,2,4)),blocks=uniqueN(g),train=mean(sapply(F,function(f) sum(f$tr)))) }
J <- rbind(CJ(n=names(A),b=c("1 week","2 weeks","4 weeks","calendar month"),buf=0L,sorted=FALSE),CJ(n=names(A),b="1 week",buf=c(7L,14L),sorted=FALSE))
R <- mclapply(seq_len(nrow(J)),function(i) one(J$n[i],J$b[i],J$buf[i]),mc.cores=NC,mc.preschedule=FALSE); stopifnot(!sapply(R,inherits,"try-error"))
tab <- function(e,b,lab) rbindlist(lapply(1:2,function(v) rbindlist(lapply(2:4,function(m) { z <- b[v,m,]-b[v,1,]; data.table(lab,measure=c("R2_bias","MAE")[v],model=MODELS[m],M1=e[v,1],value=e[v,m],change=e[v,m]-e[v,1],lo=q95(z)[1],hi=q95(z)[2],failed=sum(is.na(z))) }))))
O <- rbindlist(lapply(seq_len(nrow(J)),function(i) tab(R[[i]]$e,R[[i]]$b,data.table(site=J$n[i],blocks=J$b[i],buffer_days=J$buf[i],n_blocks=R[[i]]$blocks,train_days=round(R[[i]]$train)))))
for(u in unique(J[,paste(b,buf)])) { i <- which(J[,paste(b,buf)]==u&J$n%in%S3); O <- rbind(O,tab(Reduce(`+`,lapply(R[i],`[[`,"e"))/3,Reduce(`+`,lapply(R[i],`[[`,"b"))/3,data.table(site="ASCENT mean",blocks=J$b[i[1]],buffer_days=J$buf[i[1]],n_blocks=NA,train_days=NA))) }
fwrite(O,file.path(RES,"C_blocks_buffers.csv")); f <- function(x) sprintf("%.3f",x)
print(dcast(O[model=="M4"|site=="SouthDeKalb"&model=="M3"],site+model+measure~paste(blocks,buffer_days),value.var="change",fun.aggregate=function(x) f(x[1])))
print(O[model=="M4",.(site,measure,scheme=paste(blocks,"+",buffer_days),n_blocks,M1=f(M1),change=f(change),lo=f(lo),hi=f(hi),failed)][order(measure,site)])
print(O[model!="M4"&site%in%c("ASCENT mean","Manchester441","Manchester569","SouthDeKalb"),.(site,model,measure,scheme=paste(blocks,"+",buffer_days),change=f(change),lo=f(lo),hi=f(hi))][order(measure,site,model)])
# five-station transfer, M3 minus M1
D <- rbindlist(I$five,idcol="site"); D[,rh2:=rh^2]; X <- list(M1=desm(D,"lpa",NULL),M3=desm(D,"lpa",c("sulf","nitr"))); F <- lapply(S5,function(s) list(te=which(D$site==s),tr=D$site!=s))
tr <- function(k) sapply(X,function(x) { p <- exp(oof(x,D$lref,F,k,eq=D$site)); sapply(S5,function(s) { i <- D$site==s; sum(k[i]*abs(p-D$ref)[i])/sum(k[i]) }) })
e <- tr(rep(1,nrow(D))); pu <- fread(file.path(REPO,"aim1_composition/output/transfer_refitted_intervals.csv"))[set=="five stations"][match(S5,site)]; stopifnot(max(abs(e[,"M1"]-pu$MAE_M1),abs(e[,"M3"]-pu$MAE_M3))<1e-6)
T5 <- rbindlist(lapply(c("1 week","2 weeks","4 weeks","calendar month"),function(b) { set.seed(SEED); ds <- lapply(S5,function(s) draw(blk(D[site==s],b))); K <- lapply(seq_len(NB),function(i) unlist(lapply(ds,function(g) g()))); Z <- do.call(cbind,mclapply(K,function(k) { v <- tr(k); z <- v[,2]-v[,1]; c(z,Mean=mean(z)) },mc.cores=NC))
  z0 <- e[,2]-e[,1]; data.table(site=c(S5,"Mean"),blocks=b,n_blocks=c(sapply(S5,function(s) uniqueN(blk(D[site==s],b))),NA),change=c(z0,mean(z0)),lo=apply(Z,1,q95)[1,],hi=apply(Z,1,q95)[2,]) }))
fwrite(T5,file.path(RES,"C_transfer_blocks.csv")); print(T5[,.(site,blocks,n_blocks,change=f(change),lo=f(lo),hi=f(hi))])
