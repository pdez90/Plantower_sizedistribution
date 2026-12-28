# Shared loaders, optics, response functions, daily aggregation and month-left-out scoring for the Manchester scripts.
# Sourced by manchester_main_tests.R, manchester_flags_counter_calibration.R, manchester_period_boundary.R and manchester_small_particle_weight.R.
suppressMessages(library(data.table)); setDTthreads(2)
rd <- function(f){x<-if(grepl("gz$",f)) fread(cmd=paste("gzip -dc",f)) else fread(f); for(v in grep("^d[0-9]",names(x),value=TRUE)) set(x,which(is.na(x[[v]])),v,0); x[,time:=as.POSIXct(time,tz="UTC")]; x}   # empty size bins lie outside the range measured that month: sums cover the measured range
air <- rd("hourly_air.csv"); setnames(air,c("PM2.5","RelHumidity","Temperature"),c("ref","rh","temp"))
F1 <- rd("fidas_hourly.csv.gz"); Fa <- rd("fidasall_hourly.csv.gz"); S1 <- rd("smps_hourly.csv.gz")
# ---- optics: total Mie scattering cross-section (um^2), m = 1.52+0.002i, 0.657 um
qsca <- function(D,m=complex(real=1.52,imaginary=0.002),lam=0.657) vapply(D,function(d){
  x<-pi*d/lam; mx<-m*x; N<-as.integer(x+4*x^(1/3)+2); nd<-as.integer(max(N,Mod(mx))+16)
  L<-complex(nd+1); for(n in nd:1) L[n]<-n/mx-1/(L[n+1]+n/mx)
  p0<-cos(x);p1<-sin(x);c0<- -sin(x);c1<-cos(x);q<-0
  for(n in 1:N){p<-(2*n-1)*p1/x-p0;cc<-(2*n-1)*c1/x-c0; xi<-complex(real=p,imaginary=-cc);xi1<-complex(real=p1,imaginary=-c1)
    ta<-L[n+1]/m+n/x;tb<-L[n+1]*m+n/x; a<-(ta*p-p1)/(ta*xi-xi1);b<-(tb*p-p1)/(tb*xi-xi1)
    q<-q+(2*n+1)*(Mod(a)^2+Mod(b)^2);p0<-p1;p1<-p;c0<-c1;c1<-cc}
  2*q/x^2},0)
cat("Qsca check, water-like m=1.5, x=10 (published 2.8820):",qsca(10*0.657/pi,m=complex(real=1.5,imaginary=0)),"\n")
Sf<-function(d) ifelse(d<.3,1,exp(approx(log(c(.3,.4,.7,1,2,10)),log(c(1,.724,.34,.135,.047,.01)),log(d),rule=2)$y))
Pf<-function(d) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),d,yleft=0,yright=1)$y
T5<-function(d) Sf(d)*Pf(d); T16<-function(d) pmin(1,exp(-3.22*log10(d/.3)))
Dof<-function(x) as.numeric(sub("d","",grep("^d[0-9]",names(x),value=TRUE)))
mets<-function(x,Tf=T5,sh=1){D0<-Dof(x);D<-D0*sh;X<-as.matrix(x[,grep("^d[0-9]",names(x)),with=FALSE])
  s<-qsca(D)*pi/4*D^2*Tf(D); v<-pi/6*D^3; f<-function(w,k) as.vector(X[,k,drop=FALSE]%*%w[k])
  data.table(time=x$time,n=x$n,S25=f(s,D<2.5),V25=f(v,D<2.5),S081=f(s,D<.81),V081=f(v,D<.81),V1=f(v,D<1))}
cols<-c("S25","V25","S081","V081","V1")
daily<-function(M,pa="pa_med",minN=45,extra=NULL){
  h<-merge(air[,.(time,pa=get(pa),ref,rh,temp)],M[n>=minN],by="time"); if(!is.null(extra)) h<-merge(h,extra,by="time")
  h<-h[complete.cases(h)]; h[,day:=as.IDate(time)]
  d<-h[,c(.(nh=.N),lapply(.SD,mean)),by=day,.SDcols=setdiff(names(h),c("time","day","n"))][nh>=18]
  d[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2,yr=as.numeric(day-min(day))/365.25)]; setorder(d,day); d[]}
# ---- leave-one-month-out errors and weekly bootstrap (fixed models)
lomo<-function(d,y,xs){X<-as.matrix(cbind(1,d[,..xs]));e<-numeric(nrow(d));for(m in unique(d$mon)){i<-d$mon==m;b<-qr.coef(qr(X[!i,]),y[!i]);e[i]<-y[i]-X[i,,drop=FALSE]%*%b};e}
rm<-function(e) sqrt(mean(e^2)); BB<-5000
wkdraw<-function(d,seed=1){set.seed(seed);g<-split(seq_len(nrow(d)),d$wk);lapply(1:BB,function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE))}
