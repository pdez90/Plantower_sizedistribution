# flexible_models_functions.R   Shared by flexible_models_check.R, baseline_comparisons.R and simple_linear.R: fits, tuning, held-out predictions and week draws.
LAM <- c(.03,.1,.3,1,3,10,30,100); ELL <- c(1,2,4)
## Every fit: training rows a, test rows b, first input l, outcome y, aerosol inputs ae, weights w. Returns predictions.
aem <- function(d,ae) if(length(ae)) as.matrix(d[,..ae]) else NULL   # M1 has no aerosol inputs: an empty selection has 0 rows and broke cbind
xlin <- function(d,l,ae) cbind(1,d[[l]],d$rh,d$rh^2,d$tc,aem(d,ae))
f_lin <- function(a,b,l,y,ae,w) drop(xlin(b,l,ae)%*%.lm.fit(xlin(a,l,ae)*sqrt(w),a[[y]]*sqrt(w))$coefficients)
f_int <- function(a,b,l,y,ae,w) { X <- function(d) cbind(xlin(d,l,ae),aem(d,ae)*d$rh); drop(X(b)%*%.lm.fit(X(a)*sqrt(w),a[[y]]*sqrt(w))$coefficients) }
f_gam <- function(a,b,l,y,ae,w) { a <- as.data.frame(a); a$.w <- w; as.numeric(predict(gam(as.formula(paste(y,"~",paste0("s(",c(l,"rh","tc",ae),",k=5)",collapse="+"))),data=a,weights=.w,method="REML",select=TRUE),as.data.frame(b))) }
kprep <- function(a,b,l,ae) { v <- c(l,"rh","tc",ae); A <- as.matrix(a[,..v]); mu <- colMeans(A); s <- apply(A,2,sd); s[!is.finite(s)|s==0] <- 1; A <- t((t(A)-mu)/s); Q <- t((t(as.matrix(b[,..v]))-mu)/s); d2 <- function(x,y) pmax(outer(rowSums(x^2),rowSums(y^2),"+")-2*x%*%t(y),0); list(aa=d2(A,A)/length(v),ba=d2(Q,A)/length(v)) }
ksolve <- function(Daa,Dba,Xa,Xb,ya,w,lam,ell) { U <- chol(exp(-Daa/(2*ell^2))+diag(lam/w,nrow(Daa))); W <- backsolve(U,cbind(Xa,ya),transpose=TRUE); p <- ncol(Xa); b <- .lm.fit(W[,1:p,drop=FALSE],W[,p+1])$coefficients; al <- backsolve(U,W[,p+1]-W[,1:p,drop=FALSE]%*%b); drop(Xb%*%b+exp(-Dba/(2*ell^2))%*%al) }
tune <- function(a,l,y,ae,w,inner) { best <- c(Inf,NA,NA); K <- lapply(unique(inner),function(g) { o <- inner!=g; list(o=o,k=kprep(a[o],a[!o],l,ae)) }); X <- xlin(a,l,ae)
  for(e in ELL) for(la in LAM) { s <- 0; for(z in K) s <- s+sum(w[!z$o]*(ksolve(z$k$aa,z$k$ba,X[z$o,,drop=FALSE],X[!z$o,,drop=FALSE],a[[y]][z$o],w[z$o],la,e)-a[[y]][!z$o])^2); if(s<best[1]) best <- c(s,la,e) }; best[2:3] }
f_ker <- function(a,b,l,y,ae,w,h) { k <- kprep(a,b,l,ae); ksolve(k$aa,k$ba,xlin(a,l,ae),xlin(b,l,ae),a[[y]],w,h[1],h[2]) }
FT <- list(Linear=f_lin,`RH interactions`=f_int,GAM=f_gam)
## Held-out months within station
months_pred <- function(d,ty,ae,q,H=NULL,minn=0) { l <- if(q=="bias") "ly" else "lp"; y <- if(q=="bias") "lr" else "ly"; P <- rep(NA_real_,nrow(d)); hy <- list()
  for(s in unique(d$site)) for(mo in unique(d$mon[d$site==s])) { i <- which(d$site==s&d$mon==mo); j <- which(d$site==s&d$mon!=mo); if(uniqueN(d$mon[j])<2||length(j)<=minn) next; a <- d[j]; b <- d[i]; w <- rep(1,length(j))
    P[i] <- if(ty=="Nonlinear") { h <- if(is.null(H)) tune(a,l,y,ae,w,a$mon) else H[[paste(s,mo)]]; hy[[paste(s,mo)]] <- h; f_ker(a,b,l,y,ae,w,h) } else FT[[ty]](a,b,l,y,ae,w) }; list(P=P,H=hy) }
## Held-out stations
sites_pred <- function(d,ty,ae,H=NULL) { P <- rep(NA_real_,nrow(d)); hy <- list(); for(s in unique(d$site)) { a <- d[site!=s]; b <- d[site==s]; w <- a[,w:=1/.N,by=site]$w; w <- w/mean(w)
    P[d$site==s] <- if(ty=="Nonlinear") { h <- if(is.null(H)) tune(a,"lp","ly",ae,w,a$site) else H[[s]]; hy[[s]] <- h; f_ker(a,b,"lp","ly",ae,w,h) } else FT[[ty]](a,b,"lp","ly",ae,w) }; list(P=P,H=hy) }
q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE)
draws <- function(d,S,n,seed) { set.seed(seed); wk <- lapply(setNames(S,S),function(s) { i <- which(d$site==s); split(i,d$week[i]) }); lapply(1:n,function(b) lapply(wk,function(w) unlist(w[sample.int(length(w),replace=TRUE)],use.names=FALSE))) }
ixf <- function(d,S) lapply(setNames(S,S),function(s) which(d$site==s))
