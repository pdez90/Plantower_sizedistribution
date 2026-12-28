# London Honor Oak Park test of the Manchester fine-volume result, with Manchester rerun on the same terms.
# Follows the plan written before any London size data were seen.
# Step 3 of run_all_london.R, which makes the London inputs and sets MANCHESTER, the folder with hourly_air.csv and smps_hourly.csv.gz.
suppressMessages(library(data.table)); setDTthreads(2)
CUT<-.5; LO<-.0165; HI<-.6045; BB<-5000
gz<-function(f) if(grepl("gz$",f)) fread(cmd=paste("gzip -dc",shQuote(f))) else fread(f)
# ---- optics, as in Manchester: Mie scattering, m = 1.52+0.002i, 0.657 um
qsca <- function(D,m=complex(real=1.52,imaginary=0.002),lam=0.657) vapply(D,function(d){
  x<-pi*d/lam; mx<-m*x; N<-as.integer(x+4*x^(1/3)+2); nd<-as.integer(max(N,Mod(mx))+16)
  L<-complex(nd+1); for(n in nd:1) L[n]<-n/mx-1/(L[n+1]+n/mx)
  p0<-cos(x);p1<-sin(x);c0<- -sin(x);c1<-cos(x);q<-0
  for(n in 1:N){p<-(2*n-1)*p1/x-p0;cc<-(2*n-1)*c1/x-c0; xi<-complex(real=p,imaginary=-cc);xi1<-complex(real=p1,imaginary=-c1)
    ta<-L[n+1]/m+n/x;tb<-L[n+1]*m+n/x; a<-(ta*p-p1)/(ta*xi-xi1);b<-(tb*p-p1)/(tb*xi-xi1)
    q<-q+(2*n+1)*(Mod(a)^2+Mod(b)^2);p0<-p1;p1<-p;c0<-c1;c1<-cc}
  2*q/x^2},0)
stopifnot(abs(qsca(10*0.657/pi,m=complex(real=1.5,imaginary=0))-2.8820)<1e-3)
Sf<-function(d) ifelse(d<.3,1,exp(approx(log(c(.3,.4,.7,1,2,10)),log(c(1,.724,.34,.135,.047,.01)),log(d),rule=2)$y))
Pf<-function(d) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),d,yleft=0,yright=1)$y
TF<-list(fig5=function(d) Sf(d)*Pf(d),fig5_noatt=Sf,eq16=function(d) pmin(1,exp(-3.22*log10(d/.3))))
# ---- predictors from an hourly matrix of counts per bin. sh scales diameters; the limits stay with the instrument bins.
preds<-function(time,X,D,sh=1){k<-D>=LO&D<=HI; X<-X[,k,drop=FALSE]; D<-D[k]*sh; v<-pi/6*D^3; a<-pi/4*D^2*qsca(D)
  o<-data.table(time=time,V05=as.vector(X[,D<CUT,drop=FALSE]%*%v[D<CUT]),Vall=as.vector(X%*%v)); for(n in names(TF)) o[[n]]<-as.vector(X%*%(a*TF[[n]](D))); o}
PN<-c("V05","fig5","fig5_noatt","eq16","Vall"); MET<-c("rh","rh2","temp")
lab<-c(V05="Volume below 0.5 um",fig5="Signal, Figure 5",fig5_noatt="Signal, Figure 5, no attenuation below 0.30 um",eq16="Signal, Equation 16",Vall="Volume to 0.604 um")
hours<-function(air,P,pa="pa_med"){h<-merge(air[,.(time,pa=get(pa),ref,rh,temp)],P,by="time"); h<-h[complete.cases(h)]; h[,day:=as.IDate(time)]; h[,nh:=.N,by=day]; h[nh>=18]}
fin<-function(d){d[,`:=`(rh2=rh^2,mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)))]; setorder(d,day); d[pa>0&V05>0]}
daily<-function(air,P,pa="pa_med") fin(hours(air,P,pa)[,lapply(.SD,mean),by=day,.SDcols=c("pa","ref","rh","temp",PN)])
lomo<-function(d,y,xs){X<-as.matrix(cbind(1,d[,..xs]));e<-numeric(nrow(d));for(m in unique(d$mon)){i<-d$mon==m;b<-qr.coef(qr(X[!i,,drop=FALSE]),y[!i]);e[i]<-y[i]-X[i,,drop=FALSE]%*%b};e}
rmse<-function(e) sqrt(mean(e^2)); r2<-function(e,y) 1-sum(e^2)/sum((y-mean(y))^2)
errs<-function(d,y=log(d$pa)) sapply(PN,function(p){z<-copy(d); z[,q:=log(get(p))]; lomo(z,y,c("q",MET))})
score<-function(d,case,y=log(d$pa)){E<-errs(d,y); base<-lomo(d,y,MET); set.seed(1); g<-split(seq_len(nrow(d)),d$wk)
  W<-lapply(1:BB,function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE)); S<-t(vapply(W,function(i) sqrt(colMeans(E[i,,drop=FALSE]^2)),numeric(length(PN))))
  data.table(case=case,days=nrow(d),months=uniqueN(d$mon),predictor=lab[PN],R2=apply(E,2,r2,y=y),RMSE=sqrt(colMeans(E^2)),
    signal_minus_V05=sqrt(colMeans(E^2))-rmse(E[,"V05"]),lo=apply(S-S[,"V05"],2,quantile,.025),hi=apply(S-S[,"V05"],2,quantile,.975),
    slope=sapply(PN,function(p) coef(lm(y~log(d[[p]])+rh+rh2+temp,d))[2]),R2_weather_only=r2(base,y))}
show<-function(x) print(x[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)],nrows=200)
# ---- London
A<-fread("london_hourly_air.csv"); setnames(A,c("PM2.5","pa_rh","pa_temp"),c("ref","rh","temp")); A[,time:=as.POSIXct(time,tz="UTC")]
S<-gz("uk_air_smps_15min.csv.gz"); dc<-grep("^d[0-9]",names(S),value=TRUE); DL<-as.numeric(sub("d","",dc))/1000
hr_end<-function(date,tm) as.POSIXct(as.Date(date,"%d/%m/%Y"),tz="UTC")+as.integer(substr(tm,1,2))*3600+as.integer(substr(tm,4,5))*60
# "<0" is a value below zero and is set to 0; blanks are missing
neg<-0; for(cc in dc) if(is.character(S[[cc]])){neg<-neg+sum(S[[cc]]=="<0",na.rm=TRUE); set(S,j=cc,value=as.numeric(sub("^<0$","0",S[[cc]])))}; cat("values given as <0:",neg,"\n")
S[,end:=hr_end(date,time)]; X15<-as.matrix(S[,..dc]); good<-rowSums(is.na(X15))==0
U<-gz("uk_air_hourly.csv.gz"); U[,end:=hr_end(date,time)]; for(cc in c("pm25","cpc")) if(is.character(U[[cc]])) set(U,j=cc,value=suppressWarnings(as.numeric(U[[cc]]))) # "<" values become missing
cat("== 1. Files\n15-minute scans",nrow(S),"complete",sum(good),"; bins",length(DL),range(DL),"\n"); print(table(S$status,useNA="ifany"))
cat("time label: correlation of QUANT reference with UK-AIR PM2.5 when QUANT hour = UK-AIR hour ending plus shift (hours)\n")
for(k in -2:2) cat(k,round(cor(A$ref,U$pm25[match(A$time,U$end+k*3600)],use="complete.obs"),4)," "); cat("\n")
cr<-sapply(-2:2,function(k) cor(A$ref,U$pm25[match(A$time,U$end+k*3600)],use="complete.obs")); SHIFT<-(-2:2)[which.max(cr)]; cat("shift used",SHIFT,"\n")
S[,hr:=as.POSIXct(ceiling(as.numeric(end)/3600-1e-6)*3600,tz="UTC",origin="1970-01-01")+SHIFT*3600]
HL<-data.table(time=S$hr[good],X15[good,])[,c(.(n=.N),lapply(.SD,mean)),by=time][n>=3]; XL<-as.matrix(HL[,..dc])
tot<-merge(data.table(time=HL$time,smps=rowSums(XL)),data.table(time=U$end+SHIFT*3600,cpc=U$cpc),by="time")
cat("sum over bins / CPC total: median",round(median(tot$smps/tot$cpc,na.rm=TRUE),2),"; if dN/dlogD (32 bins per decade) it would be",round(median(tot$smps/32/tot$cpc,na.rm=TRUE),3),"; correlation",round(cor(tot$smps,tot$cpc,use="complete.obs"),2),"\n")
cat("share of 15-minute values that are whole numbers:",mean(X15[good,]==round(X15[good,])),"\n")
cat("median count per bin at",DL[DL>.25],":\n",round(apply(XL[,DL>.25],2,median),2),"\n share of zero scans:\n",round(colMeans(X15[good,DL>.25]==0),2),"\n")
PL<-preds(HL$time,XL,DL); L<-daily(A,PL)
cat("\n== 2. Overlap: hours",nrow(HL),"; complete days",nrow(L),"in",uniqueN(L$mon),"months,",format(min(L$day)),"to",format(max(L$day)),"\n"); print(L[,.N,by=mon])
cat("\n== 3. SMPS drift check, no PurpleAir: volume to 0.604 um / reference PM2.5, and SMPS/CPC count, by month\n")
tm<-tot[,.(smps_cpc=median(smps/cpc,na.rm=TRUE)),by=.(mon=format(time,"%Y-%m"))]; dr<-merge(L[,.(days=.N,vol_ref=median(Vall/ref),ref=median(ref)),by=mon],tm,by="mon"); show(dr); fwrite(dr,"london_smps_drift_by_month.csv")
cat("\nshare of volume to 0.604 um that is below 0.5 um: ",round(quantile(L$V05/L$Vall,c(.05,.5,.95)),3),"\n")
cat("\n== 4. Main test, London\n"); R<-list(score(L,"London")); show(R[[1]])
fwrite(L,"london_daily_analysis.csv")
# ---- Manchester on the same terms: SMPS alone, same size limits, the PurpleAirs' own weather
MA<-fread(file.path(MANCHESTER,"hourly_air.csv")); setnames(MA,"PM2.5","ref"); MA[,time:=as.POSIXct(time,tz="UTC")]; W<-fread("manchester_pa_weather.csv"); W[,time:=as.POSIXct(time,tz="UTC")]
MA<-merge(MA[,.(time,pa_med,ref,orh=RelHumidity,otemp=Temperature)],W[,.(time,rh=pa_rh,temp=pa_temp)],by="time")
S1<-gz(file.path(MANCHESTER,"smps_hourly.csv.gz")); S1[,time:=as.POSIXct(time,tz="UTC")]; S1<-S1[n>=9]; mc<-grep("^d[0-9]",names(S1),value=TRUE); for(v in mc) set(S1,which(is.na(S1[[v]])),v,0); DM<-as.numeric(sub("d","",mc))/1000; XM<-as.matrix(S1[,..mc])/64   # empty size bins lie outside the range measured that month: sums cover the measured range
PM<-preds(S1$time,XM,DM); M<-daily(MA,PM); per<-function(x) fifelse(x<=as.IDate("2020-08-31"),"Manchester, to Aug 2020",fifelse(x<=as.IDate("2021-08-31"),"Manchester, Sep 2020 to Aug 2021","Manchester, from Sep 2021"))
cat("\n== 5. Manchester, same terms\n"); M[,period:=per(day)]; for(p0 in unique(M$period)){R[[length(R)+1]]<-score(M[period==p0],p0); show(R[[length(R)]])}
fwrite(M,"manchester_matched_daily.csv")
# ---- planned checks
cat("\n== 6. Checks\n"); K<-list(); add<-function(d,n,...) K[[length(K)+1]]<<-score(d,n,...)
for(y in c("2020","2021")) add(L[substr(mon,1,4)==y],paste("London,",y)); add(L[day>=as.IDate("2021-01-01")],"London, from Jan 2021")
for(u in c("PA2","PA5","PA9")) add(daily(A,PL,u),paste("London,",u,"only"))
add(daily(A,preds(HL$time,XL,DL,.9)),"London, diameters x 0.9"); add(daily(A,preds(HL$time,XL,DL,1.1)),"London, diameters x 1.1")
h<-hours(A,PL); h<-fin(h); h<-h[pa>0&V05>0]; add(h,"London, hourly")
# rounding: Manchester counts rebinned to London's 32 per decade and rounded to whole numbers each hour (harsher than rounding each 15-minute scan)
ix<-findInterval(log10(DM),log10(DL)-1/64); ok<-ix>0&DM<=max(DL)*10^(1/64); XR<-t(rowsum(t(XM[,ok]),ix[ok])); DR<-DL[as.integer(colnames(XR))]
MR<-daily(MA,preds(S1$time,round(XR),DR)); MU<-daily(MA,preds(S1$time,XR,DR)); for(p0 in unique(M$period)){add(MU[per(day)==p0],paste0(p0,", London bins")); add(MR[per(day)==p0],paste0(p0,", London bins, rounded"))}
R<-rbindlist(R); K<-rbindlist(K); show(K[,.(case,days,predictor,R2,signal_minus_V05,lo,hi)]); fwrite(R,"london_main_results.csv"); fwrite(K,"london_checks.csv")
cat("\n== 7. PurpleAir/reference ratio against signal per unit volume (secondary)\n")
rat<-function(d,n) rbindlist(lapply(names(TF),function(s){z<-copy(d);z[,q:=log(get(s)/Vall)];y<-log(z$pa/z$ref);e<-lomo(z,y,c("q",MET));b<-lomo(z,y,MET);data.table(case=n,predictor=lab[s],days=nrow(z),R2_size_only=summary(lm(y~z$q))$r.squared,slope=coef(lm(y~z$q))[2],R2_out_weather=r2(b,y),R2_out_weather_size=r2(e,y))}))
RT<-rbind(rat(L,"London"),rbindlist(lapply(unique(M$period),function(p0) rat(M[period==p0],p0)))); show(RT); fwrite(RT,"london_ratio_results.csv")
cat("\n== 8. Manchester with outdoor weather. The PurpleAirs' temperature ends in March 2022, which shortens the last period above\n")
MO<-daily(MA[,.(time,pa_med,ref,rh=orh,temp=otemp)],PM); MO<-rbindlist(lapply(unique(per(MO$day)),function(p0) score(MO[per(day)==p0],paste0(p0,", outdoor weather")))); show(MO[,.(case,days,predictor,R2,signal_minus_V05,lo,hi)]); fwrite(MO,"manchester_matched_outdoor_weather.csv")
