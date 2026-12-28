# ---- part 1
suppressMessages(library(data.table)); setDTthreads(2)
rd <- function(f){x<-if(grepl("gz$",f)) fread(cmd=paste("gzip -dc",f)) else fread(f); for(v in grep("^d[0-9]",names(x),value=TRUE)) set(x,which(is.na(x[[v]])),v,0); x[,time:=as.POSIXct(time,tz="UTC")]; x}   # empty size bins lie outside the range measured that month: sums cover the measured range
air <- rd("hourly_air.csv"); setnames(air,c("PM2.5","RelHumidity","Temperature"),c("ref","rh","temp")); air[,c("PA1","PA6"):=NULL]
air <- merge(air,rd("hourly_purpleair_by_monitor.csv"),by="time",all.x=TRUE)
F1 <- rd("fidas_hourly.csv.gz"); S1 <- rd("smps_hourly.csv.gz")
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
cuts<-c(.3,.35,.4,.5,.6,.7,.81,1,1.5,2,2.5); cn<-paste0("V",cuts)
# map = function giving the diameter used for a reported diameter; dmin = smallest reported diameter kept
mets<-function(Tf=T5,map=identity,dmin=0){D<-map(D0);k0<-D0>=dmin;s<-qsca(D)*pi/4*D^2*Tf(D);v<-pi/6*D^3
  f<-function(w,k) as.vector(XF[,k&k0,drop=FALSE]%*%w[k&k0]); o<-data.table(time=F1$time,n=F1$n,S25=f(s,D<2.5),S081=f(s,D<.81))
  for(j in seq_along(cuts)) o[[cn[j]]]<-f(v,D<cuts[j]); o}
met<-c("rh","rh2","temp")
daily<-function(M,pa="pa_med",minN=45){h<-merge(air[,.(time,pa=get(pa),ref,rh,temp)],M[n>=minN],by="time");h<-h[complete.cases(h)];h[,day:=as.IDate(time)]
  d<-h[,c(.(nh=.N),lapply(.SD,mean)),by=day,.SDcols=setdiff(names(h),c("time","day","n"))][nh>=18]
  d[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2)];setorder(d,day);d[]}
lomo<-function(d,y,xs){X<-as.matrix(cbind(1,d[,..xs]));e<-numeric(nrow(d));for(m in unique(d$mon)){i<-d$mon==m;b<-qr.coef(qr(X[!i,,drop=FALSE]),y[!i]);b[is.na(b)]<-0;e[i]<-y[i]-X[i,,drop=FALSE]%*%b};e}
rm<-function(e) sqrt(mean(e^2)); r2<-function(e,y,i=seq_along(y)) 1-sum(e[i]^2)/sum((y[i]-mean(y[i]))^2)
wkdraw<-function(d,B=2000,seed=1){set.seed(seed);g<-split(seq_len(nrow(d)),d$wk);lapply(1:B,function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE))}
preds<-c("weather only","S25","V2.5","V0.81","V0.5")
ev<-function(d,boot=FALSE){y<-log(d$pa);E<-list(`weather only`=lomo(d,y,met)); for(p in preds[-1]){dd<-copy(d);dd[,q:=log(get(p))];E[[p]]<-lomo(dd,y,c("q",met))}
  o<-data.table(predictor=preds,n=nrow(d),months=uniqueN(d$mon),R2=sapply(E,r2,y=y),rmse=sapply(E,rm))
  if(boot){w<-wkdraw(d);o[,c("lo","hi"):=transpose(lapply(E,function(e) quantile(vapply(w,function(i) r2(e,y,i),0),c(.025,.975))))]
    bt<-vapply(w,function(i) rm(E$V0.5[i])-rm(E$S25[i]),0);cat("  RMSE V0.5 minus S25:",signif(rm(E$V0.5)-rm(E$S25),3),signif(quantile(bt,c(.025,.975)),3),"\n")}
  o[]}
put<-function(check,group,o){OUT[[length(OUT)+1]]<<-cbind(check=check,group=group,o);print(cbind(group=group,o[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)]))}
M<-mets(); d<-daily(M); cat("days",nrow(d),"months",uniqueN(d$mon),"\n"); stopifnot(nrow(d)==815)
cat("units: reference PM2.5 / volume below 2.5 um (g/cm3 if counts are per bin):",signif(quantile(d$ref/d$V2.5,c(.05,.5,.95)),3),"\n")

# ---- part 2
preds<-c("weather only","S25","V2.5","V0.81","V0.5"); OUT<-list()
cat("\n== A. daily, median of monitors\n"); put("daily","all days",ev(d,TRUE))
dd<-copy(d);dd[,q:=log(V0.5)];cat("  ln V0.5 alone, no weather: R2",round(r2(lomo(dd,log(d$pa),"q"),log(d$pa)),3),"; squared correlation",round(cor(log(d$pa),log(d$V0.5))^2,3),"\n")
print(round(summary(lm(log(pa)~log(V0.5)+rh+rh2+temp,d))$coef,4)); print(round(summary(lm(log(pa)~log(S25)+rh+rh2+temp,d))$coef,4))
cat("\n== B. each monitor (daily)\n"); for(m in paste0("PA",1:10)){x<-daily(M,m); if(nrow(x)>=100&&uniqueN(x$mon)>=3) put("monitor",paste0(m," ",min(x$day)," to ",max(x$day)),ev(x)) else cat(m,"days",nrow(x),"skipped\n")}
cat("\n== C. hourly\n"); h<-merge(air[,.(time,pa=pa_med,ref,rh,temp)],M[n>=45],by="time");h<-h[complete.cases(h)];cat("hours",nrow(h),"with PurpleAir<=0:",sum(h$pa<=0),"\n");h<-h[pa>0&V0.5>0&S25>0]
h[,`:=`(day=as.IDate(time),rh2=rh^2)];h[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)))]; put("hourly","all hours",ev(h,TRUE))
cat("\n== D. periods (daily)\n"); d[,per:=fifelse(day<=as.IDate("2020-08-31"),"to Aug 2020",fifelse(day<=as.IDate("2021-08-31"),"Sep 2020 to Aug 2021","from Sep 2021"))]
for(p in unique(d$per)) put("period",p,ev(d[per==p]))
cat("\n== E. humidity classes (hourly; fitted within class)\n"); h[,rhc:=cut(rh,c(0,40,60,80,101),labels=c("below 40%","40 to 60%","60 to 80%","above 80%"),right=FALSE)]
for(p in levels(h$rhc)){x<-h[rhc==p]; put("humidity, hourly",p,ev(x))}
d[,rhc:=cut(rh,c(0,40,60,80,101),labels=c("below 40%","40 to 60%","60 to 80%","above 80%"),right=FALSE)]; print(table(d$rhc))
for(p in levels(d$rhc)) if(sum(d$rhc==p)>=60) put("humidity, daily",p,ev(d[rhc==p]))
cat("\n== F. cutoff chosen in the other years, tested on the year left out\n"); d[,yb:=fifelse(day<as.IDate("2021-01-01"),"2020",format(day,"%Y"))]; y<-log(d$pa); print(table(d$yb))
fitpred<-function(tr,te,p){X<-function(z) as.matrix(cbind(1,if(is.null(p)) NULL else log(z[[p]]),z[,..met]));b<-qr.coef(qr(X(tr)),log(tr$pa));as.vector(log(te$pa)-X(te)%*%b)}
ks<-c("chosen","V0.5","S25","V2.5","weather"); EF<-data.table(day=d$day,yb=d$yb,y=y); for(k in ks) EF[[k]]<-NA_real_
for(yy in unique(d$yb)){tr<-d[yb!=yy];te<-d[yb==yy];i<-which(d$yb==yy)
  sc<-sapply(cn,function(p){z<-copy(tr);z[,q:=log(get(p))];rm(lomo(z,log(z$pa),c("q",met)))}); best<-names(which.min(sc)); cat(yy,": chosen from other years:",best,"| training RMSE by cutoff:",paste(names(sc),round(sc,3)),"\n")
  set(EF,i,"chosen",fitpred(tr,te,best));set(EF,i,"V0.5",fitpred(tr,te,"V0.5"));set(EF,i,"S25",fitpred(tr,te,"S25"));set(EF,i,"V2.5",fitpred(tr,te,"V2.5"));set(EF,i,"weather",fitpred(tr,te,NULL))}
oF<-rbindlist(lapply(ks,function(k) rbind(data.table(predictor=k,group="all three years",n=nrow(d),R2=r2(EF[[k]],y),rmse=rm(EF[[k]])),EF[,.(predictor=k,n=.N,R2=r2(get(k),y),rmse=rm(get(k))),by=.(group=yb)][,.(predictor,group,n,R2,rmse)])))
print(oF[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)])
res99<-rbindlist(OUT,fill=TRUE); fwrite(res99,"manchester_followup_fine_volume.csv"); fwrite(oF,"manchester_followup_cutoff_other_years.csv")

# ---- part 3
P<-function(x) print(x[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)])
cuts<-c(.3,.35,.4,.45,.5,.55,.6,.65,.7,.81,1,1.5,2,2.5); cn<-paste0("V",cuts)
curve<-function(d,cols=cn){y<-log(d$pa);rbindlist(lapply(cols,function(p){if(any(d[[p]]<=0)) return(NULL);z<-copy(d);z[,q:=log(get(p))];e<-lomo(z,y,c("q",met));data.table(predictor=p,R2=r2(e,y),rmse=rm(e))}))}
summ<-function(d,label){cv<-curve(d,c("S25","S081",cn));b<-cv[predictor%in%cn][which.min(rmse)]
  data.table(case=label,days=nrow(d),R2_signal=cv[predictor=="S25"]$R2,R2_V2.5=cv[predictor=="V2.5"]$R2,R2_V0.81=cv[predictor=="V0.81"]$R2,R2_V0.5=cv[predictor=="V0.5"]$R2,best_cutoff=sub("V","",b$predictor),R2_best=b$R2)}
cat("== 3. smallest FIDAS bins removed (daily, 815 days)\n")
drops<-c(`all bins`=0,`without 0.154`=.16,`without 0.154, 0.166`=.17,`without 0.154 to 0.178`=.18,`without bins below 0.25`=.25,`without bins below 0.30`=.30)
DB<-rbindlist(lapply(names(drops),function(k) summ(daily(mets(dmin=drops[k])),k))); P(DB); fwrite(DB,"manchester_followup_small_bins.csv")
M<-mets(); d<-daily(M); cat("share of volume below 0.5 um held by each of the first bins (median):",round(sapply(c(.16,.17,.18,.25,.30),function(z) median(1-daily(mets(dmin=z))$V0.5/d$V0.5)),3),"\n")

cat("\n== 7. SMPS below 0.453 um joined to FIDAS from 0.453 um\n")
sc<-grep("^d[0-9]",names(S1),value=TRUE); Ds<-as.numeric(sub("d","",sc))/1000; XS<-as.matrix(S1[,..sc])/64; cat("SMPS diameters",range(Ds),"; largest SMPS bin used",max(Ds[Ds<.453]),"\n")
hyb<-function(Tf=T5){ks<-Ds<.453; s<-qsca(Ds)*pi/4*Ds^2*Tf(Ds); v<-pi/6*Ds^3; Fm<-mets(Tf=Tf,dmin=.453)
  sm<-data.table(time=S1$time,n2=S1$n,sS=as.vector(XS[,ks]%*%s[ks])); for(j in seq_along(cuts)) sm[[paste0("s",cn[j])]]<-as.vector(XS[,ks&Ds<cuts[j],drop=FALSE]%*%v[ks&Ds<cuts[j]])
  x<-merge(Fm,sm[n2>=9],by="time"); x[,S25:=S25+sS]; x[,S081:=S081+sS]; for(p in cn) x[[p]]<-x[[p]]+x[[paste0("s",p)]]; x[,c("n2","sS",paste0("s",cn)):=NULL]; x}
H5<-hyb(); dh<-daily(H5); dh16<-daily(hyb(T16)); df<-d[day%in%dh$day]; d16<-daily(mets(Tf=T16)); cat("days with both instruments:",nrow(dh),"\n")
per<-function(x) fifelse(x<=as.IDate("2020-08-31"),"to Aug 2020 (instruments agree)",fifelse(x<=as.IDate("2021-08-31"),"Sep 2020 to Aug 2021","from Sep 2021 (instruments disagree)"))
HY<-rbindlist(lapply(unique(per(dh$day)),function(p) rbind(cbind(period=p,summ(dh[per(day)==p],"SMPS + FIDAS")),cbind(period=p,summ(df[per(day)==p],"FIDAS only, same days")),
  cbind(period=p,summ(dh16[per(day)==p],"SMPS + FIDAS, Equation 16")),cbind(period=p,summ(d16[day%in%dh$day][per(day)==p],"FIDAS only, Equation 16")))))
P(HY); fwrite(HY,"manchester_followup_smps_joined.csv")
p1<-"to Aug 2020 (instruments agree)"; cat("\ncurves, to Aug 2020: SMPS+FIDAS then FIDAS only\n"); P(cbind(curve(dh[per(day)==p1]),curve(df[per(day)==p1])[,.(R2_fidas=R2,rmse_fidas=rmse)]))
x<-dh[per(day)==p1]; xf<-df[per(day)==p1]; cat("SMPS-only volume below 0.453 um vs FIDAS volume below 0.45: median ratio",round(median(x$V0.45/xf$V0.45),3),"; correlation of logs",round(cor(log(x$V0.45),log(xf$V0.45)),3),"\n")
cat("share of volume below 0.45 um that lies below 0.154 um in the SMPS (median):",round(median(daily(data.table(time=S1$time,n=45,a=as.vector(XS[,Ds<.154]%*%(pi/6*Ds[Ds<.154]^3)),b=as.vector(XS[,Ds<.453]%*%(pi/6*Ds[Ds<.453]^3)))[S1$n>=9])[day%in%x$day][,a/b]),3),"\n")

cat("\n== 8. best cutoff by humidity class (hourly)\n")
h<-merge(air[,.(time,pa=pa_med,ref,rh,temp)],M[n>=45],by="time");h<-h[complete.cases(h)&pa>0&V0.3>0]
h[,`:=`(day=as.IDate(time),rh2=rh^2)];h[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rhc=cut(rh,c(0,40,60,80,101),labels=c("below 40%","40 to 60%","60 to 80%","above 80%"),right=FALSE))]
bestcut<-function(x,B=2000){y<-log(x$pa);E<-sapply(cn,function(p){z<-copy(x);z[,q:=log(get(p))];lomo(z,y,c("q",met))});rmse<-sqrt(colMeans(E^2));w<-wkdraw(x,B)
  bb<-vapply(w,function(i) cuts[which.min(colMeans(E[i,,drop=FALSE]^2))],0); list(rmse=rmse,best=cuts[which.min(rmse)],ci=quantile(bb,c(.025,.975)),tab=round(table(bb)/B,2))}
RH<-list(); for(p in c(levels(h$rhc),"all hours")){x<-if(p=="all hours") h else h[rhc==p]; b<-bestcut(x)
  RH[[p]]<-data.table(class=p,hours=nrow(x),weeks=uniqueN(x$wk),median_purpleair=median(x$pa),median_reference=median(x$ref),median_temp=median(x$temp),share_Oct_to_Mar=mean(month(x$day)%in%c(10:12,1:3)),best_cutoff=b$best,lo=b$ci[1],hi=b$ci[2],t(round(b$rmse,3)))
  cat(p,": share of resamples choosing each cutoff:"); print(b$tab)}
RH<-rbindlist(RH); P(RH); fwrite(RH,"manchester_followup_cutoff_by_humidity.csv")
cat("daily, two classes with enough days\n"); d[,rhc:=cut(rh,c(0,40,60,80,101),labels=c("below 40%","40 to 60%","60 to 80%","above 80%"),right=FALSE)]
for(p in c("60 to 80%","above 80%")){b<-bestcut(d[rhc==p]);cat(p,"days",sum(d$rhc==p),"best",b$best,"interval",b$ci,"\n");print(round(b$rmse,3))}

# ---- part 4
x<-dh[per(day)==p1]; xf<-df[per(day)==p1]; stopifnot(all(x$day==xf$day))
cat("SMPS volume below 0.453 um / FIDAS volume below 0.45: median ratio",round(median(x$V0.45/xf$V0.45),3),"; correlation of logs",round(cor(log(x$V0.45),log(xf$V0.45)),3),"\n")
cat("correlation of ln PurpleAir with ln SMPS volume below 0.45:",round(cor(log(x$pa),log(x$V0.45)),3)," with ln FIDAS volume below 0.45:",round(cor(log(xf$pa),log(xf$V0.45)),3),"\n")
eb<-c(.0146,.05,.1,.15,.2,.25,.3,.35,.4,.453); sb<-data.table(time=S1$time,n=45); for(j in 1:9){k<-Ds>=eb[j]&Ds<eb[j+1]; sb[[paste0("b",j)]]<-as.vector(XS[,k,drop=FALSE]%*%(pi/6*Ds[k]^3))}
sbd<-daily(sb[S1$n>=9])[day%in%x$day]; yy<-log(sbd$pa); cat("days",nrow(sbd),"\n")
P(rbindlist(lapply(1:9,function(j){z<-copy(sbd);z[,q:=log(pmax(get(paste0("b",j)),1e-9))];e<-lomo(z,yy,c("q",met));data.table(from=eb[j],to=eb[j+1],R2=r2(e,yy),share_of_volume=median(sbd[[paste0("b",j)]]/rowSums(sbd[,paste0("b",1:9),with=FALSE])))})))
for(lo in c(.1,.15,.2,.25,.3)){k<-Ds>=lo&Ds<.453; z<-daily(data.table(time=S1$time,n=45,q=as.vector(XS[,k]%*%(pi/6*Ds[k]^3)))[S1$n>=9])[day%in%x$day]; z[,q:=log(q)]; cat("SMPS volume",lo,"to 0.453: R2",round(r2(lomo(z,log(z$pa),c("q",met)),log(z$pa)),3),"\n")}
# same bands from the FIDAS on the same days, for comparison
ebf<-c(.15,.2,.25,.3,.35,.4,.453); fb<-data.table(time=F1$time,n=F1$n); for(j in 1:6){k<-D0>=ebf[j]&D0<ebf[j+1]; fb[[paste0("b",j)]]<-as.vector(XF[,k,drop=FALSE]%*%(pi/6*D0[k]^3))}
fbd<-daily(fb)[day%in%x$day]; P(rbindlist(lapply(1:6,function(j){z<-copy(fbd);z[,q:=log(pmax(get(paste0("b",j)),1e-9))];e<-lomo(z,log(z$pa),c("q",met));data.table(fidas_from=ebf[j],to=ebf[j+1],R2=r2(e,log(z$pa)),cor_with_smps_band=cor(log(z$q+0),log(pmax(sbd[[paste0("b",j+3)]],1e-9))))})))

# ---- part 5
cat("FIDAS bins per decade:",round(1/mean(diff(log10(D0[1:60]))),2),"\n")
hh<-merge(data.table(time=F1$time,nf=F1$n,i=seq_len(nrow(F1))),data.table(time=S1$time,ns=S1$n,j=seq_len(nrow(S1))),by="time")[nf>=45&ns>=9]
hh[,day:=as.IDate(time)];hh[,`:=`(wk=as.integer(floor((as.integer(day)-4)/7)),per=per(day))]; print(hh[,.(hours=.N,weeks=uniqueN(wk)),by=per])
# weekly mean spectra as dN/dlogD
wkspec<-function(p){z<-hh[per==p];w<-sort(unique(z$wk));list(F=t(sapply(w,function(k) colMeans(XF[z[wk==k]$i,,drop=FALSE])))*32,S=t(sapply(w,function(k) colMeans(XS[z[wk==k]$j,,drop=FALSE])))*64,n=sapply(w,function(k) sum(z$wk==k)))}
sgrid<-seq(.6,1.6,by=.005)
fit<-function(fm,sm,lo,hi,free=TRUE){jj<-which(Ds>=lo&Ds<=hi);ok<-fm>0&D0>=.19
  ob<-sapply(sgrid,function(s){q<-Ds[jj]/s; if(min(q)<min(D0[ok])) return(NA); r<-log(sm[jj])-approx(log(D0[ok]),log(fm[ok]),log(q))$y; if(free) mean((r-mean(r))^2) else mean(r^2)})
  k<-which.min(ob); s<-sgrid[k]; q<-Ds[jj]/s; r<-log(sm[jj])-approx(log(D0[ok]),log(fm[ok]),log(q))$y; c(s=s,count=exp(mean(r)),rms=sqrt(ob[k]),rms_at_1=sqrt(ob[which.min(abs(sgrid-1))]))}
AL<-list(); set.seed(7)
for(p in unique(hh$per)){W<-wkspec(p);fm<-colSums(W$F*W$n)/sum(W$n);sm<-colSums(W$S*W$n)/sum(W$n)
  if(p==unique(hh$per)[1]){cat("\nmean spectra, to Aug 2020 (dN/dlogD per cm3): FIDAS as reported, SMPS at nearest diameter\n");kk<-which(D0>=.15&D0<.7);print(data.table(D_fidas=D0[kk],fidas=round(fm[kk],1),smps=round(approx(log(Ds),sm,log(D0[kk]))$y,1))[,ratio:=round(fidas/smps,2)][])}
  for(rg in list(c(.25,.55),c(.20,.45),c(.30,.60),c(.25,.45))) for(fr in c(TRUE,FALSE)){
    a<-fit(fm,sm,rg[1],rg[2],fr); bt<-t(replicate(1000,{i<-sample.int(nrow(W$F),replace=TRUE);fit(colSums(W$F[i,,drop=FALSE]*W$n[i])/sum(W$n[i]),colSums(W$S[i,,drop=FALSE]*W$n[i])/sum(W$n[i]),rg[1],rg[2],fr)}))
    AL[[length(AL)+1]]<-data.table(period=p,weeks=nrow(W$F),range=paste(rg[1],"to",rg[2]),count_factor=if(fr) "free" else "fixed at 1",diameter_factor=a["s"],lo=quantile(bt[,"s"],.025,na.rm=TRUE),hi=quantile(bt[,"s"],.975,na.rm=TRUE),smps_over_fidas_count=a["count"],rms_log_misfit=a["rms"],rms_misfit_no_shift=a["rms_at_1"])}}
AL<-rbindlist(AL); P(AL); fwrite(AL,"manchester_followup_shape_alignment.csv")
# per-week factors, to Aug 2020, 0.25-0.55, count free
W<-wkspec(unique(hh$per)[1]); pw<-sapply(seq_len(nrow(W$F)),function(i) if(W$n[i]>=24) fit(W$F[i,],W$S[i,],.25,.55,TRUE)["s"] else NA); cat("weekly diameter factors, to Aug 2020: quantiles",round(quantile(pw,c(.05,.25,.5,.75,.95),na.rm=TRUE),3),"n",sum(!is.na(pw)),"\n")

# ---- part 6
# ASSUMED optics (not confirmed for the FIDAS 200 E): white light 0.40-0.70 um with equal weight, collection cone centred on 90 degrees.
lamg<-seq(.40,.70,by=.02); Dg<-exp(seq(log(.08),log(12),length.out=320)); ug<-seq(-.95,.95,length.out=11); wg<-sqrt(1-ug^2)
angfun<-function(th,N){mu<-cos(th);pi_<-numeric(N);tau<-numeric(N);pm<-0;p<-1;for(n in 1:N){pi_[n]<-p;tau[n]<-n*mu*p-(n+1)*pm;pn<-((2*n+1)*mu*p-(n+1)*pm)/n;pm<-p;p<-pn};list(pi=pi_,tau=tau)}
resp<-function(m,half){th<-(90+half*ug)*pi/180; AF<-lapply(th,angfun,N=260)
  sapply(Dg,function(d) sum(sapply(lamg,function(l){z<-mie(d,m,l);n<-1:z$N;f<-(2*n+1)/(n*(n+1))
    sum(wg*sapply(AF,function(a){S1<-sum(f*(z$a*a$pi[n]+z$b*a$tau[n]));S2<-sum(f*(z$a*a$tau[n]+z$b*a$pi[n]));(Mod(S1)^2+Mod(S2)^2)/2}))*(l/(2*pi))^2})))}
# check of the angular code in the small-particle limit: S11(90 deg) -> x^6 |(m^2-1)/(m^2+2)|^2 / 2
z<-mie(.01,1.59+0i,.55);a<-angfun(pi/2,z$N);n<-1:z$N;f<-(2*n+1)/(n*(n+1));S1<-sum(f*(z$a*a$pi[n]+z$b*a$tau[n]));S2<-sum(f*(z$a*a$tau[n]+z$b*a$pi[n]))
cat("Rayleigh check, ratio to theory:",(Mod(S1)^2+Mod(S2)^2)/2/(z$x^6*Mod((1.59^2-1)/(1.59^2+2))^2/2),"\n")
mA<-complex(real=1.52,imaginary=.002); t0<-Sys.time(); RR<-list(); for(hf in c(12,5,20)){RR[[paste(hf)]]<-list(psl=resp(1.59+0i,hf),amb=resp(mA,hf),wet=resp(1.45+0i,hf))}; print(Sys.time()-t0)
mkmap<-function(R,to){a<-cummax(R$psl);b<-cummax(R[[to]])*(1+1e-9*seq_along(Dg)); function(d) exp(approx(log(b),log(Dg),approx(log(Dg),log(a),log(d),rule=2)$y,rule=2,ties="ordered")$y)}
pts<-c(.166,.18,.2,.25,.3,.35,.4,.5,.6,.81,1,1.5,2.5)
MP<-rbindlist(lapply(names(RR),function(hf) rbindlist(lapply(c("amb","wet"),function(to) data.table(half_angle=hf,index=c(amb="1.52+0.002i",wet="1.45")[to],latex_diameter=pts,ratio=mkmap(RR[[hf]],to)(pts)/pts)))))
P(dcast(MP,latex_diameter~index+half_angle,value.var="ratio")); fwrite(MP,"manchester_followup_index_conversion.csv")
cat("monotone? share of grid steps where the response falls: latex",mean(diff(RR$`12`$psl)<0),"ambient",mean(diff(RR$`12`$amb)<0),"\n")
mapA<-mkmap(RR$`12`,"amb"); mapW<-mkmap(RR$`12`,"wet")
cat("\n== SMPS shape test of the conversion (to Aug 2020, 0.25 to 0.55 um, count factor free; no PurpleAir data)\n")
W<-wkspec(unique(hh$per)[1]);fm<-colSums(W$F*W$n)/sum(W$n);sm<-colSums(W$S*W$n)/sum(W$n)
conv<-function(mp){Dn<-mp(D0);jac<-c(diff(log(Dn))/diff(log(D0)),NA);jac[length(jac)]<-jac[length(jac)-1];list(D=Dn,f=fm/pmax(jac,.05))}
mis<-function(Dx,fx,lo=.25,hi=.55){jj<-which(Ds>=lo&Ds<=hi);ok<-fx>0&D0>=.17&is.finite(fx);o<-order(Dx[ok]);r<-log(sm[jj])-approx(log(Dx[ok][o]),log(fx[ok][o]),log(Ds[jj]),ties=mean)$y;c(rms=sqrt(mean((r-mean(r,na.rm=TRUE))^2,na.rm=TRUE)),count=exp(mean(r,na.rm=TRUE)))}
print(rbind(`as reported`=mis(D0,fm),`all diameters x1.1`=mis(D0*1.1,fm),`all diameters x1.2`=mis(D0*1.2,fm),`converted to 1.52+0.002i`=do.call(mis,unname(conv(mapA))),`converted to 1.45`=do.call(mis,unname(conv(mapW)))))
cat("\n== PurpleAir tests with converted diameters (daily, 815 days)\n")
CV<-rbind(summ(d,"as reported"),summ(daily(mets(map=mapA)),"converted to 1.52+0.002i"),summ(daily(mets(map=mapW)),"converted to 1.45"),summ(daily(mets(map=mkmap(RR$`5`,"amb"))),"converted to 1.52, half-angle 5"),summ(daily(mets(map=mkmap(RR$`20`,"amb"))),"converted to 1.52, half-angle 20"),
  summ(daily(mets(Tf=T16)),"as reported, Equation 16"),summ(daily(mets(Tf=T16,map=mapA)),"converted to 1.52+0.002i, Equation 16"),summ(daily(mets(map=function(x) x*1.1)),"all diameters x1.1"),summ(daily(mets(map=function(x) x*1.2)),"all diameters x1.2"))
P(CV); fwrite(CV,"manchester_followup_converted_diameters.csv")
cat("\nimplied density (reference PM2.5 / volume below 2.5 um), median: as reported",round(median(d$ref/d$V2.5),2),"; converted to 1.52:",round(median(daily(mets(map=mapA))[,ref/V2.5]),2),"; converted to 1.45:",round(median(daily(mets(map=mapW))[,ref/V2.5]),2),"\n")
dir.create("intermediate",showWarnings=FALSE); save(RR,Dg,file="intermediate/mie_response.RData")

# ---- part 7
g<-function(chk,grp,p) res99[check==chk&group==grp&predictor==p]$R2
B<-rbind(data.table(row="All 815 days",fine=g("daily","all days","V0.5"),signal=g("daily","all days","S25")),
 data.table(row="Hourly values",fine=g("hourly","all hours","V0.5"),signal=g("hourly","all hours","S25")),
 data.table(row="Year left out",fine=oF[predictor=="chosen"&group=="all three years"]$R2,signal=oF[predictor=="S25"&group=="all three years"]$R2),
 data.table(row="To Aug 2020",fine=g("period","to Aug 2020","V0.5"),signal=g("period","to Aug 2020","S25")),
 data.table(row="Sep 2020 to Aug 2021",fine=g("period","Sep 2020 to Aug 2021","V0.5"),signal=g("period","Sep 2020 to Aug 2021","S25")),
 data.table(row="From Sep 2021",fine=g("period","from Sep 2021","V0.5"),signal=g("period","from Sep 2021","S25")),
 data.table(row="RH 60 to 80%",fine=g("humidity, daily","60 to 80%","V0.5"),signal=g("humidity, daily","60 to 80%","S25")),
 data.table(row="RH above 80%",fine=g("humidity, daily","above 80%","V0.5"),signal=g("humidity, daily","above 80%","S25")),
 data.table(row="Without three smallest bins",fine=DB[case=="without 0.154 to 0.178"]$R2_V0.5,signal=DB[case=="without 0.154 to 0.178"]$R2_signal),
 data.table(row="Diameters converted to 1.52",fine=CV[case=="converted to 1.52+0.002i"]$R2_V0.5,signal=CV[case=="converted to 1.52+0.002i"]$R2_signal),
 data.table(row="SMPS below 0.45 µm (142 days)",fine=HY[period==p1&case=="SMPS + FIDAS"]$R2_V0.5,signal=HY[period==p1&case=="SMPS + FIDAS"]$R2_signal))
P(B); mm<-res99[check=="monitor"]; cat("monitors: fine volume R2 range",round(range(mm[predictor=="V0.5"]$R2),3),"; signal",round(range(mm[predictor=="S25"]$R2),3),"; n monitors",uniqueN(mm$group),"\n")
cA<-conv(mapA); A<-rbind(data.table(s="SMPS",D=Ds,f=sm),data.table(s="FIDAS as reported",D=D0,f=fm),data.table(s="FIDAS converted to 1.52",D=cA$D,f=cA$f))[D>=.17&D<=.62&f>0]
P(dcast(A[s!="SMPS"][,.(s,D=round(D,3),f)],D~s,value.var="f")[1:12]); fwrite(B,"manchester_followup_summary.csv"); fwrite(A,"manchester_followup_spectra.csv")
cat("mis after conversion over other ranges:\n"); for(rg in list(c(.2,.45),c(.3,.6),c(.25,.45))) print(round(rbind(reported=mis(D0,fm,rg[1],rg[2]),x1.1=mis(D0*1.1,fm,rg[1],rg[2]),x1.2=mis(D0*1.2,fm,rg[1],rg[2]),converted=mis(cA$D,cA$f,rg[1],rg[2])),3))

# ---- part 8
suppressMessages({library(ggplot2);library(patchwork)})
# Shows: Follow-up checks. A: line plot, diameter across, number of particles per size step up, for the SMPS, FIDAS as reported and FIDAS converted to 1.52. B: dot plot of R2 by check for fine volume and modeled signal; fine volume 0.89 to 0.99, signal 0.67 to 0.87.
# Methods:
# 1. Hourly FIDAS and SMPS number distributions were averaged over hours with both instruments from December 2019 to August 2020.
# 2. FIDAS diameters were converted from latex (1.59) to refractive index 1.52 + 0.002i with Mie scattering, assuming white light collected within 12 degrees of 90 degrees.
# 3. Daily ln(PurpleAir PM2.5) was predicted from ln(volume below 0.5 um) or ln(modeled signal to 2.5 um), each with RH, RH squared and temperature.
# 4. R2 is for calendar months left out of the fit; in "Year left out" the size limit was chosen and the model fitted in the other two years.
# 5. In the last row, sizes below 0.45 um come from the SMPS, for 142 days up to August 2020.
th<-theme_classic(base_size=9)+theme(axis.text=element_text(size=7,colour="black"),plot.title=element_text(size=9),legend.text=element_text(size=8),legend.title=element_blank(),plot.tag=element_text(face="bold",size=10))
col<-c(SMPS="black",`FIDAS as reported`="#D55E00",`FIDAS converted to 1.52`="#0072B2")
lab<-A[,.SD[which.max(D)],by=s]
pa<-ggplot(A,aes(D,f,colour=s,linetype=s,shape=s))+geom_line(linewidth=.6)+geom_point(data=A[s!="SMPS"],size=1.2)+scale_x_log10(breaks=c(.2,.25,.3,.4,.5,.6),limits=c(.17,.62))+scale_y_log10(breaks=c(5,10,20,50,100,200,500,1000))+
  scale_colour_manual(values=col)+scale_linetype_manual(values=c(SMPS="solid",`FIDAS as reported`="22",`FIDAS converted to 1.52`="solid"))+scale_shape_manual(values=c(SMPS=NA,`FIDAS as reported`=17,`FIDAS converted to 1.52`=16))+
  labs(x="Particle diameter (µm)",y=expression("Particles per cm"^3*" per size decade"),title="Number distribution, Dec 2019 to Aug 2020",tag="a")+th+theme(legend.position=c(.02,.02),legend.justification=c(0,0),legend.key.width=unit(.9,"cm"),legend.background=element_blank())
Bl<-melt(B,id="row",variable.name="p",value.name="R2"); Bl[,row:=factor(row,rev(B$row))]; Bl[,p:=factor(p,c("fine","signal"),c("Volume below 0.5 µm","Modeled signal"))]
pb<-ggplot(Bl,aes(R2,row,colour=p,shape=p))+geom_vline(xintercept=c(.6,.7,.8,.9,1),colour="grey90",linewidth=.3)+geom_point(size=2)+scale_colour_manual(values=c(`Volume below 0.5 µm`="#0072B2",`Modeled signal`="#D55E00"))+scale_shape_manual(values=c(16,17))+
  scale_x_continuous(limits=c(.6,1),breaks=seq(.6,1,.1))+labs(x=expression(R^2*" in data left out of the fit"),y=NULL,title="Prediction of PurpleAir readings",tag="b")+th+theme(legend.position="bottom",legend.margin=margin(0,0,0,0))
ggsave("figure4_followup_checks.png",pa+pb+plot_layout(widths=c(1,1)),width=7.2,height=3.5,dpi=400); graphics.off()

