# synthetic_purpleair.R: synthetic daily PurpleAir PM2.5 on the real ASCENT size distributions
#
# HOW TO USE
#   source("./ascent_purpleair/mechanism/median_rule/scripts/synthetic_purpleair.R")
#   ix <- syn_days("Rubidoux")                         # rows of D (daily table) and DV (daily volume by size bin); several stations = pooled
#   M  <- syn_measures(DV[ix,])                        # volume, diameters, V1 and V3 signals for those days
#   tr <- syn_truth(ix, M[,"V3"])                      # fits PurpleAir = station intercept + station RH slope + k x signal to the REAL data
#   set.seed(1); Y <- syn_purpleair(tr, level="b", block="week", R=1000)      # days x 1000 matrix of synthetic PurpleAir PM2.5, ug/m3
#   Me <- syn_measures(DV[ix,]*syn_size_error(ix, .10, "drift"))              # the same measures with 10% size-data error
#   DV2 <- syn_decorrelate(ix, .5)                     # days whose size ranges have half the real between-range correlation
#   E  <- syn_rmse(syn_design(ix, M), syn_week(ix), Y) # held-out-week RMSE, models x replicates
#
# NOISE: level "a" sensor only (SYN_SENSOR below), "b" real held-out residuals of the fitted truth (upper bound: includes model error),
#        "c" pattern of b, SD midway between a and b.   block = "week" (main), "day" (independent) or "3week": unit whose sign flips together
# UNITS: volume um3/cm3; diameters nm; signals 1e-6 m2 per m3 of air (um2/cm3); PurpleAir CF=1, ug/m3
source("./ascent_purpleair/mechanism/median_rule/scripts/mech_helpers.R")
SYN_DATE <- as.Date(D$day,origin="1970-01-01"); SYN_K <- um>=.10; SYN_S <- cbind(V1=S(um,"V1"),V3=S(um,"V3"))
SYN_EDGE <- c(.10,.20,.30,.40,.50,.60); SYN_G <- findInterval(um,SYN_EDGE)+1                 # 7 size ranges, the first below 0.10 um
# relative SD of one sensor and the share of its variance that is shared within a week. Set by 11_synthetic_noise.R from co-located sensors within 100 m
SYN_SENSOR <- if(file.exists(MO("J_sensor_noise.csv"))) fread(MO("J_sensor_noise.csv")) else NULL
syn_days <- function(sites,no_july=FALSE) which(D$site%in%sites&!(no_july&D$site=="Rubidoux"&SYN_DATE>=as.Date("2024-07-18")&SYN_DATE<=as.Date("2024-07-30")))
syn_measures <- function(V) { t<-rowSums(V); C<-V%*%upper.tri(diag(length(um)),TRUE)/t; j<-pmin(rowSums(C<.5)+1,length(um)); i<-seq_along(t); b<-ifelse(j>1,C[cbind(i,pmax(j-1,1))],0); sau<-function(k) 1000*rowSums(V[,k])/as.vector(V[,k]%*%(1/um[k]))
  cbind(vol=rowSums(V[,SYN_K]),mmd=1000*um[j]*10^((1/128)*((.5-b)/(C[cbind(i,j)]-b)-.5)),smd10=sau(um>=.10),smd25=sau(um>=.25),V%*%SYN_S) }
syn_base <- function(ix) do.call(cbind,lapply(unique(D$site[ix]),function(s) cbind(D$site[ix]==s,(D$site[ix]==s)*D$rh[ix])))
syn_week <- function(ix) split(seq_along(ix),paste(D$site[ix],D$week[ix]))
syn_cv <- function(X,w,Y) { Y<-as.matrix(Y); Q<-qr.Q(qr(X)); E<-Y-Q%*%crossprod(Q,Y); for(a in w) { q<-Q[a,,drop=FALSE]; E[a,]<-solve(diag(length(a))-tcrossprod(q),E[a,,drop=FALSE]) }; E }   # exact leave-one-week-out errors
syn_design <- function(ix,M) { B<-syn_base(ix); z<-function(v) as.vector(scale(v)); v<-z(M[,"vol"]); o<-list(`Volume`=v); for(d in c("mmd","smd10","smd25")) o[[paste0("Volume + ",d)]]<-cbind(v,z(M[,d])); for(d in c("mmd","smd10","smd25")) o[[paste0("Volume x ",d)]]<-cbind(v,z(M[,d]),v*z(M[,d])); o$V1<-z(M[,"V1"]); o$V3<-z(M[,"V3"]); lapply(o,function(x) cbind(B,x)) }
syn_rmse <- function(X,w,Y) t(sapply(X,function(x) sqrt(colMeans(syn_cv(x,w,Y)^2))))            # models x replicates
syn_truth <- function(ix,signal,extra=0) { y<-D$pa[ix]; X<-cbind(syn_base(ix),signal); b<-.lm.fit(X,y)$coefficients; p<-ncol(X); stopifnot(b[p]>0); k<-b[p]*mean(signal)/mean(signal+extra); list(ix=ix,mu=pmax(0,as.vector(X[,-p]%*%b[-p]+k*(signal+extra))),k=k,res=as.vector(syn_cv(X,syn_week(ix),y))) }
syn_noise <- function(tr,level="b",block="week",R=1000) { ix<-tr$ix; s<-D$site[ix]; n<-length(ix); u<-function(b) { g<-switch(b,day=seq_len(n),week=paste(s,D$week[ix]),`3week`=paste(s,D$week[ix]%/%3)); as.integer(factor(g)) }
  q<-SYN_SENSOR[match(s,site)]; sa<-q$rel_sd*tr$mu; if(level=="a") { g<-u("week"); return(sa*(sqrt(q$week_share)*matrix(rnorm(max(g)*R),ncol=R)[g,]+sqrt(1-q$week_share)*matrix(rnorm(n*R),n))) }
  f<-1; if(level=="c") { rms<-function(v) ave(v,s,FUN=function(z) sqrt(mean(z^2))); f<-(rms(sa)+rms(tr$res))/2/rms(tr$res) }; g<-u(block); f*tr$res*matrix(sample(c(-1,1),max(g)*R,TRUE),ncol=R)[g,] }
syn_purpleair <- function(tr,level="b",block="week",R=1000) pmax(tr$mu+syn_noise(tr,level,block,R),0)
syn_size_error <- function(ix,sd,mode=c("random","drift")) { mode<-match.arg(mode); if(mode=="random") return(matrix(exp(rnorm(length(ix)*7,0,sd)),ncol=7)[,SYN_G])
  z<-matrix(0,length(ix),2); for(s in unique(D$site[ix])) { i<-D$site[ix]==s; w<-D$week[ix][i]; a<-seq(min(w),max(w)); for(j in 1:2) z[i,j]<-as.numeric(stats::filter(c(rnorm(1),rnorm(length(a)-1,0,sqrt(1-.81))),.9,"recursive"))[w-min(w)+1] }; exp(sd/sqrt(2)*(z[,1]+outer(z[,2],log(um/.3)/log(.81/.3)))) }
syn_decorrelate <- function(ix,share) { V<-DV[ix,]; if(share==1) return(V); s<-D$site[ix]; for(q in unique(s)) { i<-which(s==q); G<-rowsum(t(V[i,]),SYN_G); G<-t(G); Z<-apply(G,2,function(v) qnorm(rank(v,ties.method="first")/(length(v)+1))); C<-cor(Z); T<-chol(share*C+(1-share)*diag(7)); H<-chol(C); N<-scale(Z)%*%solve(H)%*%T; Gn<-sapply(1:7,function(j) sort(G[,j])[rank(N[,j],ties.method="first")]); V[i,]<-V[i,]*(Gn/G)[,SYN_G] }; V }
