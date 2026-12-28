# ---- part 1
suppressMessages(library(data.table)); setDTthreads(2)
P0<-"./"
e<-new.env(); old<-setwd(P0); sys.source("manchester_shared_main.R",envir=e); setwd(old)   # loaders, optics, mets, daily, lomo
fl<-with(e,{
 v05<-function(x){D<-Dof(x);X<-as.matrix(x[,grep("^d[0-9]",names(x)),with=FALSE]);data.table(time=x$time,V05=as.vector(X[,D<.5,drop=FALSE]%*%(pi/6*D[D<.5]^3)))}
 one<-function(Fx,lab,keep=NULL){d<-daily(mets(Fx),extra=v05(Fx)); if(!is.null(keep)) d<-d[keep(d)]
  y<-log(d$pa); r2<-function(p){dd<-copy(d);dd[,a:=log(get(p))];er<-lomo(dd,y,c("a","rh","rh2","temp"));1-sum(er^2)/sum((y-mean(y))^2)}
  data.table(data=lab,days=nrow(d),months=uniqueN(d$mon),R2_fine_volume=r2("V05"),R2_signal=r2("S25"),R2_volume_2.5=r2("V25"))}
 d1<-daily(mets(F1)); 
 rbind(one(F1,"Flag 1 only (main analysis)"),one(Fa,"Flags 1 and 2"),one(Fa,"Flags 1 and 2, days absent from the main analysis",function(d) !d$day%in%d1$day))})
print(fl); fwrite(fl,paste0(P0,"manchester_flag2_sensitivity.csv"))

# ---- part 2
suppressMessages(library(data.table)); setDTthreads(2); P0<-"./"
rd<-function(f){x<-if(grepl("gz$",f)) fread(cmd=paste("gzip -dc",f)) else fread(f); for(v in grep("^d[0-9]",names(x),value=TRUE)) set(x,which(is.na(x[[v]])),v,0); x[,time:=as.POSIXct(time,tz="UTC")]; x}   # empty size bins lie outside the range measured that month: sums cover the measured range
S<-rd(paste0(P0,"smps_hourly.csv.gz")); Fd<-rd(paste0(P0,"fidas_hourly.csv.gz")); C<-rd(paste0(P0,"manchester_cpc_hourly.csv"))
Dof<-function(x) as.numeric(sub("d","",grep("^d[0-9]",names(x),value=TRUE))); mat<-function(x) as.matrix(x[,grep("^d[0-9]",names(x)),with=FALSE])
Ds<-Dof(S); Df<-Dof(Fd); cat("SMPS bins",length(Ds),range(Ds)," n col range",range(S$n),"\nFIDAS bins",length(Df),range(Df),"\n")
Xs<-mat(S)/64; Xf<-mat(Fd)
s<-data.table(time=S$time,ns=S$n,Ns=rowSums(Xs),Ns20=rowSums(Xs[,Ds>=.2,drop=FALSE]),Ns100=rowSums(Xs[,Ds>=.1,drop=FALSE]))[ns>=9]
f<-data.table(time=Fd$time,nf=Fd$n,Nf=rowSums(Xf),Nf2056=rowSums(Xf[,Df>=.2&Df<.56,drop=FALSE]))[nf>=45]
s[,Ns2056:=rowSums(Xs[S$n>=9,Ds>=.2&Ds<.56,drop=FALSE])]
C[,serial:=as.character(serial)]
h<-merge(merge(C[,.(time,serial,cpc)],s,by="time"),f,by="time",all.x=TRUE); h[,day:=as.IDate(time)]
d<-h[,.(nh=.N,cpc=mean(cpc),Ns=mean(Ns),Ns20=mean(Ns20),Ns100=mean(Ns100),Ns2056=mean(Ns2056),Nf=mean(Nf,na.rm=TRUE),Nf2056=mean(Nf2056,na.rm=TRUE),nfh=sum(!is.na(Nf))),by=.(serial,day)][nh>=12]
d[,`:=`(smps_cpc=Ns/cpc,fidas_cpc=ifelse(nfh>=12,Nf/cpc,NA),share20=Ns20/Ns,fidas_smps=ifelse(nfh>=12,Nf2056/Ns2056,NA),mon=format(day,"%Y-%m"))]
cat("days by counter:\n"); print(d[,.(days=.N,first=min(day),last=max(day)),by=serial])
m<-d[,.(days=.N,cpc=median(cpc),smps_total=median(Ns),smps_cpc=median(smps_cpc),fidas_cpc=median(fidas_cpc,na.rm=TRUE),share_above_0.2=median(share20),fidas_smps_0.2_0.56=median(fidas_smps,na.rm=TRUE)),by=.(serial,mon)][order(mon,serial)]
print(m[,lapply(.SD,function(x) if(is.numeric(x)) signif(x,3) else x)],nrows=80)
# overlap of the two counters
ov<-dcast(C,time~serial,value.var="cpc"); setnames(ov,c("time","a","b")); ov<-ov[!is.na(a)&!is.na(b)]; cat("two counters together: hours",nrow(ov),"median 3772/3750",median(ov$b/ov$a),"IQR",quantile(ov$b/ov$a,c(.25,.75)),"\n")
# steps: 30 days before vs after, within one counter
ev<-data.table(date=as.IDate(c("2020-05-26","2020-09-01","2021-02-10","2021-06-24","2021-08-24","2021-09-16","2022-07-01")),lab=c("SMPS latex check","FIDAS/SMPS starts rising","Counter comparison starts","SMPS latex checks","Second FIDAS/SMPS step","Counter comparison","Largest later step"))
st<-rbindlist(lapply(seq_len(nrow(ev)),function(i) rbindlist(lapply(unique(d$serial),function(sr){b<-d[serial==sr&day>=ev$date[i]-30&day<ev$date[i]];a<-d[serial==sr&day>=ev$date[i]&day<ev$date[i]+30]
 if(nrow(b)<7||nrow(a)<7) return(NULL); r<-function(v) median(a[[v]],na.rm=TRUE)/median(b[[v]],na.rm=TRUE)
 data.table(date=ev$date[i],event=ev$lab[i],counter=sr,days_before=nrow(b),days_after=nrow(a),cpc=r("cpc"),smps_total=r("Ns"),smps_cpc=r("smps_cpc"),smps_above_0.2=r("Ns20"),smps_0.2_0.56=r("Ns2056"),fidas_0.2_0.56=r("Nf2056"),fidas_cpc=r("fidas_cpc"),fidas_smps=r("fidas_smps"))}))))
print(st[,lapply(.SD,function(x) if(is.numeric(x)&&!inherits(x,"IDate")) round(x,2) else x)])
fwrite(d,paste0(P0,"manchester_counter_comparison_daily.csv")); fwrite(m,paste0(P0,"manchester_counter_comparison_by_month.csv")); fwrite(st,paste0(P0,"manchester_counter_comparison_steps.csv"))

# ---- part 3
C<-fread(paste0(P0,"manchester_cpc_hourly.csv"),colClasses=c(serial="character")); C[,time:=as.POSIXct(time,tz="UTC")]; C[,counter:=ifelse(serial=="3750180101","3750","3772")]
Dm<-Ds/1000; ok<-S$n>=9
s<-data.table(time=S$time[ok],Ns=rowSums(Xs[ok,]),Ns20=rowSums(Xs[ok,Dm>=.2]),Ns2056=rowSums(Xs[ok,Dm>=.2&Dm<.56]),Ns100=rowSums(Xs[ok,Dm<.1]))
h<-merge(merge(C[,.(time,counter,cpc)],s,by="time"),f,by="time",all.x=TRUE); h[,day:=as.IDate(time)]
d<-h[,.(nh=.N,cpc=mean(cpc),Ns=mean(Ns),Ns20=mean(Ns20),Ns2056=mean(Ns2056),Nsub100=mean(Ns100),Nf=mean(Nf,na.rm=TRUE),Nf2056=mean(Nf2056,na.rm=TRUE),nfh=sum(!is.na(Nf))),by=.(counter,day)][nh>=12]
d[nfh<12,c("Nf","Nf2056"):=NA]; d[,`:=`(smps_cpc=Ns/cpc,fidas_cpc=Nf2056/cpc,share20=Ns20/Ns,fidas_smps=Nf2056/Ns2056,mon=format(day,"%Y-%m"))]
md<-function(x) median(x,na.rm=TRUE)
m<-d[,.(days=.N,cpc=md(cpc),smps_total=md(Ns),smps_cpc=md(smps_cpc),smps_0.2_0.56=md(Ns2056),fidas_0.2_0.56=md(Nf2056),fidas_cpc=md(fidas_cpc),share_above_0.2=md(share20),fidas_smps=md(fidas_smps)),by=.(counter,mon)][order(mon,counter)]
options(width=200); print(m[,lapply(.SD,function(x) if(is.numeric(x)) signif(x,3) else x)],nrows=80)
st<-rbindlist(lapply(seq_len(nrow(ev)),function(i) rbindlist(lapply(c("3750","3772"),function(sr){b<-d[counter==sr&day>=ev$date[i]-30&day<ev$date[i]];a<-d[counter==sr&day>=ev$date[i]&day<ev$date[i]+30]
 if(nrow(b)<7||nrow(a)<7) return(NULL); r<-function(v) md(a[[v]])/md(b[[v]])
 data.table(date=ev$date[i],event=ev$lab[i],counter=sr,days_before=nrow(b),days_after=nrow(a),cpc=r("cpc"),smps_total=r("Ns"),smps_cpc=r("smps_cpc"),smps_0.2_0.56=r("Ns2056"),fidas_0.2_0.56=r("Nf2056"),fidas_cpc=r("fidas_cpc"),share_above_0.2=r("share20"),fidas_smps=r("fidas_smps"))}))))
print(st[,lapply(.SD,function(x) if(is.numeric(x)&&!inherits(x,"IDate")) round(x,2) else x)])
# daily values around 24 Aug 2021 and correlation of SMPS total with counter by period
print(d[counter=="3772"&day>=as.IDate("2021-08-17")&day<=as.IDate("2021-08-31"),.(day,cpc=round(cpc),smps=round(Ns),smps_cpc=round(smps_cpc,2),fidas_cpc=round(fidas_cpc,4),fidas_smps=round(fidas_smps,2))])
print(d[,.(days=.N,r_log=cor(log(Ns),log(cpc))),by=.(counter,period=fifelse(day<as.IDate("2020-09-01"),"to Aug 2020",fifelse(day<as.IDate("2021-08-24"),"Sep 2020 to 23 Aug 2021","from 24 Aug 2021")))])
fwrite(d,paste0(P0,"manchester_counter_comparison_daily.csv")); fwrite(m,paste0(P0,"manchester_counter_comparison_by_month.csv")); fwrite(st,paste0(P0,"manchester_counter_comparison_steps.csv"))

# ---- part 4
air<-rd(paste0(P0,"hourly_air.csv")); setnames(air,c("PM2.5","RelHumidity","Temperature"),c("ref","rh","temp"))
qs<-e$qsca; T5<-e$T5
Dm<-Ds/1000; ks<-qs(Dm)*pi/4*Dm^2*T5(Dm); vs<-pi/6*Dm^3; kf<-qs(Df)*pi/4*Df^2*T5(Df); vf<-pi/6*Df^3; f25<-Df<2.5
hs<-data.table(time=S$time,Rs=as.vector(Xs%*%ks)/as.vector(Xs%*%vs))[S$n>=9]
hf<-data.table(time=Fd$time,Rf=as.vector(Xf[,f25]%*%kf[f25])/as.vector(Xf[,f25]%*%vf[f25]))[Fd$n>=45]
h<-air[,.(time,pa=pa_med,ref,rh=rh/100,temp)]; h<-h[complete.cases(h)]; h<-merge(merge(h,hs,by="time",all.x=TRUE),hf,by="time",all.x=TRUE); h[,day:=as.IDate(time)]
dd<-h[,.(nh=.N,pa=mean(pa),ref=mean(ref),rh=mean(rh),temp=mean(temp),Rs=mean(Rs,na.rm=TRUE),nRs=sum(!is.na(Rs)),Rf=mean(Rf,na.rm=TRUE),nRf=sum(!is.na(Rf))),by=day][nh>=18&pa>=1&ref>=1]
Cc<-fread(paste0(P0,"manchester_composition_daily.csv")); Cc[,day:=as.IDate(date)]; for(v in c("Org","SO4","NO3","NH4","Chl")) Cc[get(v)<0,(v):=0]
Cc<-Cc[n_acsm_h>=18&!is.na(Org)]; Cc[,`:=`(sum3=Org+SO4+NO3)]; Cc<-Cc[sum3>.2]; Cc[,`:=`(sulf=SO4/sum3,nitr=NO3/sum3,mass=ifelse(!is.na(BC)&n_bc_h>=18,Org+SO4+NO3+NH4+Chl+BC,NA))]
dd<-merge(dd,Cc[,.(day,sulf,nitr,mass,sum3)],by="day"); dd[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2,
  per=fifelse(day<as.IDate("2020-09-01"),"to Aug 2020",fifelse(day<as.IDate("2021-08-24"),"Sep 2020 to 23 Aug 2021","from 24 Aug 2021")))]
cat("days with weather, PurpleAir, reference and composition:",nrow(dd),"; with 18 SMPS hours:",sum(dd$nRs>=18),"; with 18 FIDAS hours:",sum(dd$nRf>=18),"; with mass target:",sum(!is.na(dd$mass)),"\n")
lomoP<-function(d,y,xs){X<-as.matrix(cbind(1,d[,..xs]));p<-numeric(nrow(d));for(m in unique(d$mon)){i<-d$mon==m;if(sum(!i)<ncol(X)+5){p[i]<-NA;next};b<-qr.coef(qr(X[!i,,drop=FALSE]),y[!i]);b[is.na(b)]<-0;p[i]<-X[i,,drop=FALSE]%*%b};p}
fit<-function(d,Rv,target="ref",extra=NULL,BB=2000){d<-copy(d); d[,`:=`(lR=log(get(Rv)),tg=get(target))]; d[,`:=`(lpa=log(pa),ltg=log(tg))]; d[,B:=lpa-ltg]
  sets<-list(M1=NULL,M2="lR",M3=c("sulf","nitr"),M4=c("lR","sulf","nitr")); w<-{set.seed(1);g<-split(seq_len(nrow(d)),d$wk);lapply(1:BB,function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE))}
  P2<-lapply(sets,function(s) lomoP(d,d$ltg,c("lpa","rh","rh2","temp",s,extra))); P1<-lapply(sets,function(s) lomoP(d,d$B,c("ltg","rh","rh2","temp",s,extra)))
  r2B<-function(pB,i=seq_len(nrow(d))) 1-sum((pB[i]-d$B[i])^2)/sum((d$B[i]-mean(d$B[i]))^2); mae<-function(p,i=seq_len(nrow(d))) mean(abs(exp(p[i])-d$tg[i]))
  rbindlist(lapply(names(sets),function(m){pb<-d$lpa-P2[[m]]; pb1<-d$lpa-P2$M1; bt<-vapply(w,function(i) mae(P2[[m]],i)-mae(P2$M1,i),0); br<-vapply(w,function(i) r2B(pb,i)-r2B(pb1,i),0); b1<-vapply(w,function(i) r2B(P1[[m]],i)-r2B(P1$M1,i),0)
    data.table(model=m,days=nrow(d),months=uniqueN(d$mon),R2_bias=r2B(P1[[m]]),dR2_bias=r2B(P1[[m]])-r2B(P1$M1),dR2b_lo=quantile(b1,.025),dR2b_hi=quantile(b1,.975),R2_calib=r2B(pb),dR2_calib=r2B(pb)-r2B(pb1),dR2c_lo=quantile(br,.025),dR2c_hi=quantile(br,.975),MAE=mae(P2[[m]]),dMAE=mae(P2[[m]])-mae(P2$M1),dMAE_lo=quantile(bt,.025),dMAE_hi=quantile(bt,.975))}))}
ds<-dd[nRs>=18]; dfi<-dd[nRf>=18]
OUT<-list(); add<-function(lab,x) OUT[[lab]]<<-cbind(version=lab,x)
add("1. SMPS sizes, FIDAS reference (main)",fit(ds,"Rs"))
for(p in unique(ds$per)) add(paste("1.",p),fit(ds[per==p],"Rs"))
ds[,`:=`(p2=as.numeric(per=="Sep 2020 to 23 Aug 2021"),p3=as.numeric(per=="from 24 Aug 2021"))]; add("1. with period intercepts",fit(ds,"Rs",extra=c("p2","p3")))
add("2. SMPS sizes, ACSM + black carbon mass as target",fit(ds[!is.na(mass)&mass>=1],"Rs","mass"))
add("3. FIDAS sizes, FIDAS reference (shared errors)",fit(dfi,"Rf"))
add("3. FIDAS sizes on the SMPS days",fit(dfi[day%in%ds$day],"Rf"))
res<-rbindlist(OUT); options(width=230); print(res[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)],nrows=60)
cat("days by period (SMPS version):\n"); print(ds[,.N,by=per]); cat("median PA",median(ds$pa),"ref",median(ds$ref),"PA/ref",median(ds$pa/ds$ref),"; sd of B",sd(log(ds$pa/ds$ref)),"; sd ln Rs",sd(log(ds$Rs)),"; sd ln Rf",sd(log(dfi$Rf)),"\n")
cat("median ln Rs by period:\n"); print(ds[,.(Rs=median(Rs),sulf=median(sulf),nitr=median(nitr)),by=per])
fwrite(res,paste0(P0,"manchester_calibration_replication.csv")); fwrite(dd,paste0(P0,"manchester_calibration_days.csv"))

