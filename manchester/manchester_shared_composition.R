# Shared set-up for the Manchester composition scripts: hourly data, optics, composition table K, the Mie response and diameter
# conversion (mapfor), signals (sigrow), volume (vol) and the composition models (run_models).
# Sourced by manchester_composition_and_instrument_checks.R, manchester_acsm_sensitivity.R, manchester_laser_humidity.R and manchester_attenuation_and_growth.R.
suppressMessages(library(data.table)); setDTthreads(2)
rd <- function(f){x<-if(grepl("gz$",f)) fread(cmd=paste("gzip -dc",f)) else fread(f); for(v in grep("^d[0-9]",names(x),value=TRUE)) set(x,which(is.na(x[[v]])),v,0); x[,time:=as.POSIXct(time,tz="UTC")]; x}   # empty size bins lie outside the range measured that month: sums cover the measured range
air <- rd("hourly_air.csv"); setnames(air,c("PM2.5","RelHumidity","Temperature"),c("ref","rh","temp")); air[,c("PA1","PA6"):=NULL]
air <- merge(air,rd("hourly_purpleair_by_monitor.csv"),by="time",all.x=TRUE)
F1 <- rd("fidas_hourly.csv.gz")
mie <- function(d,m,lam){x<-pi*d/lam; mx<-m*x; N<-as.integer(x+4*x^(1/3)+2); nd<-as.integer(max(N,Mod(mx))+16)
  L<-complex(nd+1); for(n in nd:1) L[n]<-n/mx-1/(L[n+1]+n/mx)
  p0<-cos(x);p1<-sin(x);c0<- -sin(x);c1<-cos(x);a<-complex(N);b<-complex(N)
  for(n in 1:N){p<-(2*n-1)*p1/x-p0;cc<-(2*n-1)*c1/x-c0; xi<-complex(real=p,imaginary=-cc);xi1<-complex(real=p1,imaginary=-c1)
    ta<-L[n+1]/m+n/x;tb<-L[n+1]*m+n/x; a[n]<-(ta*p-p1)/(ta*xi-xi1);b[n]<-(tb*p-p1)/(tb*xi-xi1);p0<-p1;p1<-p;c0<-c1;c1<-cc}
  list(a=a,b=b,x=x,N=N)}
qsca <- function(D,m=complex(real=1.52,imaginary=0.002),lam=0.657) vapply(D,function(d){z<-mie(d,m,lam);n<-1:z$N;2*sum((2*n+1)*(Mod(z$a)^2+Mod(z$b)^2))/z$x^2},0)
cat("Qsca check (published 2.8820):",qsca(10*0.657/pi,m=complex(real=1.5,imaginary=0)),"\n")
Sf<-function(d) ifelse(d<.3,1,exp(approx(log(c(.3,.4,.7,1,2,10)),log(c(1,.724,.34,.135,.047,.01)),log(d),rule=2)$y))
Pf<-function(d) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),d,yleft=0,yright=1)$y
T5<-function(d) Sf(d)*Pf(d); T16<-function(d) pmin(1,exp(-3.22*log10(d/.3)))
dc<-grep("^d[0-9]",names(F1),value=TRUE); D0<-as.numeric(sub("d","",dc)); XF<-as.matrix(F1[,..dc])
met<-c("rh","rh2","temp")
lomo<-function(d,y,xs){X<-as.matrix(cbind(1,d[,..xs]));e<-numeric(nrow(d));for(m in unique(d$mon)){i<-d$mon==m;b<-qr.coef(qr(X[!i,,drop=FALSE]),y[!i]);b[is.na(b)]<-0;e[i]<-y[i]-X[i,,drop=FALSE]%*%b};e}
rm<-function(e) sqrt(mean(e^2)); r2<-function(e,y,i=seq_along(y)) 1-sum(e[i]^2)/sum((y[i]-mean(y[i]))^2)
wkdraw<-function(d,B=2000,seed=1){set.seed(seed);g<-split(seq_len(nrow(d)),d$wk);lapply(1:B,function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE))}
# hourly base table: same hours as the 815-day analysis
H<-merge(air[,.(time,pa=pa_med,ref,rh,temp)],F1[n>=45,.(time)],by="time"); H<-H[complete.cases(H)]; H[,day:=as.IDate(time)]
H[,nh:=.N,by=day]; H<-H[nh>=18]; H[,row:=match(time,F1$time)]; cat("hours",nrow(H),"days",uniqueN(H$day),"\n"); stopifnot(uniqueN(H$day)==815)
# composition
for(f in c("manchester_composition_daily.csv","manchester_composition_daily_goodonly.csv")) cat(f,file.size(f),format(file.mtime(f)),"\n")
C<-fread("manchester_composition_daily.csv"); C[,day:=as.IDate(date)]; setnames(C,gsub("\\.","",names(C)))
days<-data.table(day=sort(unique(H$day))); days[,per:=fifelse(day<=as.IDate("2020-08-31"),"to Aug 2020",fifelse(day<=as.IDate("2021-08-31"),"Sep 2020 to Aug 2021","from Sep 2021"))]
C<-merge(days,C,by="day",all.x=TRUE); C[,`:=`(acsm=!is.na(Org),bc=!is.na(BC),x25=!is.na(Fe_PM25)&!is.na(Ca_PM25),x10=!is.na(Fe_PM10)&!is.na(Ca_PM10))]
cat("\n== Step 1. Coverage among the 815 size days\n"); print(C[,.(days=.N,ACSM=sum(acsm),BC=sum(bc),ACSM_and_BC=sum(acsm&bc),XACT_PM2.5=sum(x25),XACT_PM10=sum(x10),all_three=sum(acsm&bc&(x25|x10))),by=per]); print(C[,.(per="all",days=.N,ACSM=sum(acsm),BC=sum(bc),ACSM_and_BC=sum(acsm&bc),XACT_PM2.5=sum(x25),XACT_PM10=sum(x10))])
# compounds, volume fractions, index, kappa
dens<-c(org=1.4,as=1.77,an=1.72,ac=1.53,bc=1.8); nre<-c(org=1.50,as=1.53,an=1.55,ac=1.64,bc=1.85); kim<-c(org=0,as=0,an=0,ac=0,bc=.71); kap<-c(org=.15,as=.5,an=.6,ac=.5,bc=0)
comp<-function(C,norg=1.50){m<-cbind(org=C$Org,as=C$SO4*132.14/96.06,an=C$NO3*80.04/62,ac=pmax(C$Chl,0)*53.49/35.45,bc=C$BC); m[m<0]<-0; v<-sweep(m,2,dens,"/"); vf<-v/rowSums(v); nn<-nre; nn["org"]<-norg
  data.table(day=C$day,mass=rowSums(m),vol=rowSums(v),n=as.vector(vf%*%nn),k=as.vector(vf%*%kim),kappa=as.vector(vf%*%kap),vf)}
K<-comp(C); K<-K[!is.na(n)]; cat("\ndays with ACSM and BC:",nrow(K),"\n")
print(round(sapply(K[,.(n,k,kappa,org,as,an,ac,bc,mass)],quantile,c(.05,.25,.5,.75,.95)),3))
# mass closure against reference PM2.5 and FIDAS volume below 1 um (daily)
v1<-as.vector(XF[H$row,D0<1,drop=FALSE]%*%(pi/6*D0[D0<1]^3)); Hd<-H[,.(ref=mean(ref),rh=mean(rh),temp=mean(temp),pa=mean(pa),V1=mean(v1[.I])),by=day]
Z<-merge(K,Hd,by="day"); cat("\nACSM+BC mass / reference PM2.5: median",round(median(Z$mass/Z$ref),2),"; 10-90%",round(quantile(Z$mass/Z$ref,c(.1,.9)),2),"; correlation",round(cor(Z$mass,Z$ref),3),"\n")
Z<-merge(Z,days,by="day"); print(Z[,.(days=.N,mass_over_ref=round(median(mass/ref),2),r=round(cor(mass,ref),3),comp_volume_over_FIDAS_V1=round(median(vol/V1),2),r_vol=round(cor(vol,V1),3)),by=per])
load("intermediate/mie_response.RData"); lamg<-seq(.40,.70,by=.02); ug<-seq(-.95,.95,length.out=11); wg<-sqrt(1-ug^2)
angfun<-function(th,N){mu<-cos(th);pi_<-numeric(N);tau<-numeric(N);pm<-0;p<-1;for(n in 1:N){pi_[n]<-p;tau[n]<-n*mu*p-(n+1)*pm;pn<-((2*n+1)*mu*p-(n+1)*pm)/n;pm<-p;p<-pn};list(pi=pi_,tau=tau)}
resp<-function(m,half=12){th<-(90+half*ug)*pi/180; AF<-lapply(th,angfun,N=260)
  sapply(Dg,function(d) sum(sapply(lamg,function(l){z<-mie(d,m,l);n<-1:z$N;f<-(2*n+1)/(n*(n+1))
    sum(wg*sapply(AF,function(a){S1<-sum(f*(z$a*a$pi[n]+z$b*a$tau[n]));S2<-sum(f*(z$a*a$tau[n]+z$b*a$pi[n]));(Mod(S1)^2+Mod(S2)^2)/2}))*(l/(2*pi))^2})))}
t0<-Sys.time(); r1<-resp(complex(real=1.52,imaginary=.002)); print(Sys.time()-t0); cat("matches cached response:",all.equal(r1,RR$`12`$amb),"\n")

# ---- part 2
psl<-cummax(RR$`12`$psl); RC<-new.env()
mapfor<-function(n,k){key<-sprintf("%.3f_%.2f",n,k); if(is.null(RC[[key]])) RC[[key]]<-cummax(resp(complex(real=n,imaginary=k)))*(1+1e-9*seq_along(Dg)); b<-RC[[key]]
  function(d) exp(approx(log(b),log(Dg),approx(log(Dg),log(psl),log(d),rule=2)$y,rule=2,ties="ordered")$y)}
r005<-function(x) round(x/.005)*.005
sigrow<-function(rows,D,m,vcut=.5){q<-qsca(D,m)*pi/4*D^2; k<-D<2.5; X<-XF[rows,,drop=FALSE]
  list(S5=as.vector(X[,k,drop=FALSE]%*%(q*T5(D))[k]),S16=as.vector(X[,k,drop=FALSE]%*%(q*T16(D))[k]))}
vol<-function(rows,D,cut=.5) as.vector(XF[rows,D<cut,drop=FALSE]%*%(pi/6*D[D<cut]^3))
run_models<-function(K,tag){Hc<-H[day%in%K$day]; Hc<-merge(Hc,K[,.(day,n,k,kappa)],by="day"); setorder(Hc,time)
  aw<-pmin(Hc$rh/100,.95); Hc[,gf:=round((1+kappa*aw/(1-aw))^(1/3),2)]
  mA<-complex(real=1.52,imaginary=.002); mapA2<-mapfor(1.52,.002); DA2<-mapA2(D0)
  o<-sigrow(Hc$row,D0,mA); Hc[,`:=`(A_S5=o$S5,A_S16=o$S16,A_V=vol(row,D0),A_V25=vol(row,D0,2.5))]
  o<-sigrow(Hc$row,DA2,mA); Hc[,`:=`(A2_S5=o$S5,A2_S16=o$S16,A2_V=vol(row,DA2))]
  for(v in c("B_S5","B_S16","B_V","C_S5","C_S16","D_S5","D_S16","D_V","Dd_S5","Dd_S16")) Hc[,(v):=NA_real_]
  for(dy in unique(Hc$day)){i<-which(Hc$day==dy); n<-Hc$n[i[1]]; k<-Hc$k[i[1]]; rows<-Hc$row[i]
    DB<-mapfor(r005(n),.002)(D0); mB<-complex(real=n,imaginary=.002); o<-sigrow(rows,DB,mB); set(Hc,i,c("B_S5","B_S16","B_V"),list(o$S5,o$S16,vol(rows,DB)))
    DD<-mapfor(r005(n),round(k,2))(D0); mD<-complex(real=n,imaginary=k); o<-sigrow(rows,DD,mD); set(Hc,i,c("Dd_S5","Dd_S16","D_V"),list(o$S5,o$S16,vol(rows,DD)))
    for(g in unique(Hc$gf[i])){j<-i[Hc$gf[i]==g]; w<-1/g^3
      o<-sigrow(Hc$row[j],DB*g,mB*w+1.33*(1-w)); set(Hc,j,c("C_S5","C_S16"),list(o$S5,o$S16))
      o<-sigrow(Hc$row[j],DD*g,mD*w+1.33*(1-w)); set(Hc,j,c("D_S5","D_S16"),list(o$S5,o$S16))}}
  saveRDS(Hc,file.path("intermediate",paste0("composition_hourly_signals_",tag,".rds"))); Hc}
dir.create("intermediate",showWarnings=FALSE)
