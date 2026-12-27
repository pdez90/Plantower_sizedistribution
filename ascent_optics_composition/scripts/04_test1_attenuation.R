# 04_test1_attenuation.R: how strong should the loss of small particles be? T = S x P^alpha, model A, whole weeks held out, untransformed daily ratio.
source("scripts/config.R"); source("scripts/optics.R"); source(file.path(PAPER,"ascent_purpleair/mechanism/primary_v3/scripts/scan_diameter.R")); AL <- c(0,.25,.5,1,2); B <- 1000
hb <- readRDS(file.path(PAPER,"ascent_purpleair/mechanism/primary_v3/output/hourly_bins.rds")); nh <- hb$h[,.N,by=.(site,day)][N>=18]; h <- hb$h[,i:=.I][nh[,.(site,day)],on=.(site,day)][site%in%S3]; N1 <- hb$N[h$i,]
ralpha <- function(N,d) { s <- csec(d,M0)[,"sca"]; w <- sapply(AL,function(a) s*S_eff(d)*(if(a==0) 1 else P_fig5(d)^a)); r <- (N%*%w)/as.vector(N%*%vol1(d)); colnames(r) <- paste0("a",AL); r }
X <- readRDS(L("hours.rds")); set <- list()
for(d in c("measured","corrected")) { um1 <- if(d=="measured") hb$um else scan_true(hb$um); um2 <- if(d=="measured") X$um else scan_true(X$um)
  a <- cbind(h[,.(site,day,week,pa,ref)],ralpha(N1,um1)); set[[paste("size-only days",d,sep="|")]] <- a[,c(.(ratio=mean(pa)/mean(ref)),lapply(.SD,mean)),by=.(site,day,week),.SDcols=paste0("a",AL)]
  b <- cbind(X$z[,.(site,day)],ralpha(X$N,um2))[,lapply(.SD,mean),by=.(site,day)]; set[[paste("533 days",d,sep="|")]] <- merge(X$D[site%in%S3,.(site,day,week,ratio=pa/ref)],b,by=c("site","day")) }
## Leave-one-week-out simple regression from weekly sums. w = how often each week was drawn; all copies of a week are held out together
prep <- function(d) { k <- as.character(d$week); lapply(paste0("a",AL),function(v) { x <- d[[v]]; y <- d$ratio; rowsum(cbind(1,x,y,x^2,x*y,y^2),k) }) }
sse_out <- function(S,tr) { n<-tr[,1];b<-(tr[,5]-tr[,2]*tr[,3]/n)/(tr[,4]-tr[,2]^2/n);a<-(tr[,3]-b*tr[,2])/n; S[,6]-2*a*S[,3]-2*b*S[,5]+a^2*S[,1]+2*a*b*S[,2]+b^2*S[,4] }
score <- function(P,w=rep(1,nrow(P[[1]]))) { j <- which(w>0); w <- w[j]; T <- lapply(P,function(S) S[j,,drop=FALSE]); tot <- lapply(T,function(S) colSums(S*w)); W <- length(j); n <- tot[[1]][1]
  one <- lapply(seq_along(T),function(a) sse_out(T[[a]],sweep(-T[[a]]*w,2,tot[[a]],`+`))*w)                                                   # held-out squared error by week
  inner <- sapply(seq_along(T),function(a) { S <- T[[a]]; vapply(seq_len(W),function(q) { t2 <- tot[[a]]-S[q,]*w[q]; o <- seq_len(W)[-q]; sum(sse_out(S[o,,drop=FALSE],sweep(-S[o,,drop=FALSE]*w[o],2,t2,`+`))*w[o]) },0) }); pick <- max.col(-inner,"first")
  M <- do.call(cbind,one); e <- c(colSums(M),sum(M[cbind(seq_len(W),pick)])); tt <- tot[[1]]; sst <- tt[6]-tt[3]^2/n; list(rmse=sqrt(e/n),r2=1-e/sst,pick=tabulate(pick,length(AL))/W) }
NM <- c(paste("alpha",AL),"nested"); out <- list(); pk <- list(); BS <- list()
for(s in names(set)) { P <- lapply(S3,function(st) prep(set[[s]][site==st])); names(P) <- S3; E <- lapply(P,score); set.seed(101)
  dr <- lapply(P,function(p) lapply(seq_len(B),function(b) tabulate(sample.int(nrow(p[[1]]),replace=TRUE),nrow(p[[1]])))); bs <- mclapply(seq_len(B),function(b) { x <- lapply(S3,function(st) score(P[[st]],dr[[st]][[b]])); list(rmse=sapply(x,`[[`,"rmse"),r2=sapply(x,`[[`,"r2")) },mc.cores=CORES)
  g <- function(what,f) { e <- sapply(E,`[[`,what); rownames(e) <- NM; z <- lapply(bs,function(q) { v <- q[[what]]; dimnames(v) <- dimnames(e); v }); est <- f(cbind(e,Mean=rowMeans(e))); bb <- sapply(z,function(v) f(cbind(v,Mean=rowMeans(v)))); q <- apply(matrix(bb,nrow=length(est)),1,q95); list(est,q) }
  days <- c(set[[s]][,.N,by=site][match(S3,site),N],set[[s]][,.N]); for(what in c("r2","rmse")) { for(m in NM) { r <- g(what,function(v) v[m,]); out[[length(out)+1]] <- data.table(set=s,kind="value",measure=what,model=m,site=c(S3,"Mean"),days=days,est=r[[1]],lo=r[[2]][1,],hi=r[[2]][2,]) }
    for(m in list(c("nested","alpha 1"),c("alpha 0","alpha 1"),c("alpha 0.25","alpha 1"),c("alpha 0.5","alpha 1"),c("alpha 2","alpha 1"))) { r <- g(what,function(v) if(what=="r2") v[m[1],]-v[m[2],] else v[m[2],]-v[m[1],]); out[[length(out)+1]] <- data.table(set=s,kind="improvement",measure=what,model=paste(m,collapse=" over "),site=c(S3,"Mean"),days=days,est=r[[1]],lo=r[[2]][1,],hi=r[[2]][2,]) } }
  pk[[s]] <- data.table(set=s,site=S3,t(sapply(E,`[[`,"pick"))|>as.data.table()|>setnames(paste("alpha",AL))); BS[[s]] <- list(E,bs) }
A <- rbindlist(out); A[,cell:=sprintf("%.3f (%.3f, %.3f)",est,lo,hi)]; fwrite(A[,-"cell"],O("3_test1_attenuation.csv")); PK <- rbindlist(pk); fwrite(PK,O("3_test1_alpha_chosen.csv"))
# advantage of alpha 0 over 1: change when diameters are corrected (paired: same seeds and weeks)
for(s in c("size-only days","533 days")) { a <- BS[[paste0(s,"|measured")]]; b <- BS[[paste0(s,"|corrected")]]; f <- function(r) { r <- if(is.matrix(r)) r else sapply(r,`[[`,"rmse"); v <- r[4,]-r[1,]; c(v,mean(v)) }; e <- f(b[[1]])-f(a[[1]]); bb <- sapply(seq_len(B),function(i) f(b[[2]][[i]]$rmse)-f(a[[2]][[i]]$rmse)); cat(s,": change in the advantage of alpha 0 over alpha 1 (RMSE) after correcting diameters:",sprintf("%s %+.4f (%+.4f, %+.4f)",c(S3,"Mean"),e,apply(bb,1,q95)[1,],apply(bb,1,q95)[2,]),"\n",sep="  ") }
for(s in names(set)) { cat("\n#####",s,"\n"); print(dcast(A[set==s],measure+kind+factor(model,unique(model))~factor(site,c(S3,"Mean")),value.var="cell"),nrows=60) }; cat("\nShare of held-out weeks in which each alpha was chosen\n"); print(PK[,lapply(.SD,function(v) if(is.numeric(v)) round(v,2) else v)])
saveRDS(set,L("test1_days.rds"))
