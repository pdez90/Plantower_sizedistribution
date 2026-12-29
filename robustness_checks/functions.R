# functions.R  Shared by the exploratory checks of Section S21. Models M1 to M4 as in the paper; plan in plan.md.
suppressPackageStartupMessages({library(data.table); library(parallel)}); setDTthreads(1); options(width=220,datatable.print.nrows=400)
REPO <- normalizePath(".."); RES <- "results"; INPUTS <- "local_only/inputs.rds"; # daily values, not in the repository
NB <- as.integer(Sys.getenv("NB","2000")); SEED <- 20261229L; NC <- max(1L,detectCores()-3L)
S3 <- c("Rubidoux","LookRock","SouthDeKalb"); S5 <- c(S3,"QueensCollege","Lawrenceville"); MODELS <- paste0("M",1:4)
TERMS <- list(M1=NULL,M2="lR",M3=c("sulf","nitr"),M4=c("lR","sulf","nitr"))
q95 <- function(x) unname(quantile(x,c(.025,.975),na.rm=TRUE))
# columns every sample needs: day, pa, ref, rh (fraction), temp, sulf, nitr, lR
prep <- function(d) { d <- copy(d)[order(day)]; d[,`:=`(lpa=log(pa),lref=log(ref),mon=format(as.Date(day,origin="1970-01-01"),"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)))][,B:=lpa-lref][] }
desm <- function(d,first,terms) { X <- cbind(1,d[[first]],d$rh,d$rh^2,d$temp/10); for(v in terms) X <- cbind(X,d[[v]]); X }
wls <- function(X,y,w) { i <- w>0; Xw <- X[i,,drop=FALSE]*w[i]; tryCatch(solve(crossprod(Xw,X[i,,drop=FALSE]),crossprod(Xw,y[i]),tol=1e-14),error=function(e) rep(NA_real_,ncol(X))) }
# groups excluded in turn. train[[g]]: rows that may be used for training when g is excluded
folds <- function(d,buffer=0) { D <- as.integer(d$day); lapply(split(seq_len(nrow(d)),d$mon),function(te) { m <- d$mon[te[1]]; a <- as.integer(as.Date(paste0(m,"-01"))); b <- as.integer(seq(as.Date(paste0(m,"-01")),by="month",length.out=2)[2])-1L; list(te=te,tr=D<a-buffer|D>b+buffer) }) }
# predictions of one linear model with every group left out, weights k; also the smearing factor of the training days
oof <- function(X,y,F,k,smear=FALSE,eq=NULL) { p <- rep(NA_real_,length(y)); s <- p; for(f in F) { if(!any(k[f$te]>0)) next; w <- k*f$tr; if(sum(w>0)<ncol(X)+5) next
    if(!is.null(eq)) { t <- ave(w,eq,FUN=sum); w <- ifelse(t>0,w/t,0) }; b <- wls(X,y,w); p[f$te] <- X[f$te,,drop=FALSE]%*%b; if(smear) { i <- w>0; s[f$te] <- sum(w[i]*exp(y[i]-X[i,,drop=FALSE]%*%b))/sum(w[i]) } }; if(smear) list(p=p,s=s) else p }
draw <- function(g) { G <- split(seq_along(g),g); function() tabulate(unlist(G[sample.int(length(G),replace=TRUE)],use.names=FALSE),length(g)) }
