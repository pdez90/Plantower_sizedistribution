# Does a better optical response give a better calibration? Exploratory; plan.md was written before this was scored.
#   Rscript optical_response_to_calibration.R <London folder> <ascent_size_bins_518_days.csv.gz> <output folder>
# The London folder is london/ after its run_all_london.R has been run, steps 5 and 6 included (inputs and tables are read from it, nothing is written there).
# At every site the daily averages of PurpleAir and the reference are taken over the hours that have particle sizes, so that the readings and the sizes describe the same hours. The days are the same as in the London scripts.
# Section 2 repeats the point estimates with averages over all valid hours of the day, as in the London scripts, and stops if they do not reproduce the London tables. All-hours averages are used for nothing else.
# The ASCENT hourly table holds PurpleAir values and is not shared. Takes about 2 minutes on 4 cores. NB (environment) sets the number of resamples.
suppressMessages({library(data.table); library(parallel)}); setDTthreads(1); options(width=250)
a<-commandArgs(TRUE); LON<-a[1]; ASB<-a[2]; OUT<-a[3]; dir.create(OUT,showWarnings=FALSE,recursive=TRUE); NB<-as.integer(Sys.getenv("NB","2000")); CORES<-as.integer(Sys.getenv("CORES","4"))
LO<-.0165; HI<-.6045; GRID<-seq(.05,.32,by=.005); W0<-.01; HOUSING<-2.7; LASER<-4.8; M0<-complex(real=1.52,imaginary=.002)
gz<-function(f) if(grepl("gz$",f)) fread(cmd=paste("gzip -dc",shQuote(f))) else fread(f); lf<-function(f) file.path(LON,f)
MAN<-lf("../manchester")
# ---- optics, as in the London and small-particle scripts
qsca<-function(D,m=M0,lam=.657) vapply(D,function(d){x<-pi*d/lam; mx<-m*x; N<-as.integer(x+4*x^(1/3)+2); nd<-as.integer(max(N,Mod(mx))+16)
  L<-complex(nd+1); for(n in nd:1) L[n]<-n/mx-1/(L[n+1]+n/mx); p0<-cos(x);p1<-sin(x);c0<- -sin(x);c1<-cos(x);q<-0
  for(n in 1:N){p<-(2*n-1)*p1/x-p0;cc<-(2*n-1)*c1/x-c0; xi<-complex(real=p,imaginary=-cc);xi1<-complex(real=p1,imaginary=-c1)
    ta<-L[n+1]/m+n/x;tb<-L[n+1]*m+n/x; a<-(ta*p-p1)/(ta*xi-xi1);b<-(tb*p-p1)/(tb*xi-xi1); q<-q+(2*n+1)*(Mod(a)^2+Mod(b)^2);p0<-p1;p1<-p;c0<-c1;c1<-cc}
  2*q/x^2},0)
stopifnot(abs(qsca(10*.657/pi,complex(real=1.5,imaginary=0))-2.8820)<1e-3)
Sf<-function(d) ifelse(d<.3,1,exp(approx(log(c(.3,.4,.7,1,2,10)),log(c(1,.724,.34,.135,.047,.01)),log(d),rule=2)$y))
Pf<-function(d) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),d,yleft=0,yright=1)$y
es<-function(t) 6.112*exp(17.62*t/(243.12+t))
# Hourly signals. First NC columns: diameters as reported (Figure 5, no attenuation, then one column per midpoint). Next NC columns: the same after growth to the humidity at the laser.
# rh (%) and temp (C) are those of the PurpleAir housing; the dew point is kept, the housing is HOUSING and the laser LASER warmer than outdoors.
signals<-function(X,D,rh,temp,kappa){k<-D>=LO&D<=HI; X<-X[,k,drop=FALSE]; D<-D[k]; aw<-pmin(rh*es(temp)/es(temp-HOUSING+LASER)/100,.95); g<-round((1+kappa*aw/(1-aw))^(1/3),2)
  one<-function(g0){f<-1/g0^3; Dw<-D*g0; q<-pi/4*Dw^2*qsca(Dw,M0*f+1.33*(1-f))*Sf(Dw); cbind(q*Pf(Dw),q,q*sapply(GRID,function(d) plogis((Dw-d)/W0)))}
  dry<-X%*%one(1); wet<-dry; for(u in unique(g)){j<-which(g==u); wet[j,]<-X[j,,drop=FALSE]%*%one(u)}; list(S=cbind(dry,wet),vol=as.vector(X%*%(pi/6*D^3)),g=g)}
NC<-2+length(GRID); JA<-1; JB<-2; JC<-NC+1; JD<-NC+2; CE<-JD:(2*NC); CE0<-2:NC; MID<-c(NA,NA,GRID,NA,NA,GRID)       # candidates for the estimated rows; the first of each is "no attenuation"
# daily response per unit volume (mean of hourly signal/volume) and ln of the daily mean signal, for the days of d
site<-function(name,d,hday,X,D,rh,temp,kappa){s<-signals(X,D,rh,temp,kappa); i<-match(hday,d$day); ok<-!is.na(i); n<-as.vector(table(factor(i[ok],seq_len(nrow(d))))); stopifnot(n>=18)
  list(name=name,d=d,LR=log(rowsum(s$S[ok,]/s$vol[ok],i[ok])/n),Q=log(rowsum(s$S[ok,],i[ok])/n),kappa=kappa,growth=median(s$g[ok]),growth95=unname(quantile(s$g[ok],.95)))}
fold<-function(d){d[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2,lpa=log(pa),lref=log(ref),B=log(pa/ref))]; setorder(d,day); d[]}
days<-function(air,stime){h<-air[complete.cases(air[,.(pa,ref,rh,temp)])]; h[,`:=`(row=match(time,stime),day=as.IDate(time))]
  d<-h[,.(nh=.N,ns=sum(!is.na(row)),pa=mean(pa),ref=mean(ref),pa_sizes=mean(pa[!is.na(row)]),ref_sizes=mean(ref[!is.na(row)]),rh=mean(rh)/100,temp=mean(temp)),by=day][nh>=18&ns>=18&pa>=1&ref>=1]; list(h=h[!is.na(row)&day%in%d$day],d=d)}
# ---- London (steps 3 and 4 of the London scripts)
A<-fread(lf("london_hourly_air.csv")); setnames(A,c("PM2.5","pa_rh","pa_temp","pa_med"),c("ref","rh","temp","pa")); A[,time:=as.POSIXct(time,tz="UTC")]
S<-gz(lf("uk_air_smps_15min.csv.gz")); dc<-grep("^d[0-9]",names(S),value=TRUE); DL<-as.numeric(sub("d","",dc))/1000; hr_end<-function(date,tm) as.POSIXct(as.Date(date,"%d/%m/%Y"),tz="UTC")+as.integer(substr(tm,1,2))*3600+as.integer(substr(tm,4,5))*60
for(cc in dc) if(is.character(S[[cc]])) set(S,j=cc,value=as.numeric(sub("^<0$","0",S[[cc]]))); S[,end:=hr_end(date,time)]; X15<-as.matrix(S[,..dc]); good<-rowSums(is.na(X15))==0
U<-gz(lf("uk_air_hourly.csv.gz")); U[,end:=hr_end(date,time)]; pm<-suppressWarnings(as.numeric(U$pm25)); SHIFT<-(-2:2)[which.max(sapply(-2:2,function(k) cor(A$ref,pm[match(A$time,U$end+k*3600)],use="complete.obs")))]
S[,hr:=as.POSIXct(ceiling(as.numeric(end)/3600-1e-6)*3600,tz="UTC",origin="1970-01-01")+SHIFT*3600]; HL<-data.table(time=S$hr[good],X15[good,])[,c(.(n=.N),lapply(.SD,mean)),by=time][n>=3]; XL<-as.matrix(HL[,..dc])
num<-function(v){v<-trimws(as.character(v)); b<-startsWith(v,"<")&!is.na(v); n<-suppressWarnings(as.numeric(sub("^<","",v))); fifelse(b,.5*n,n)}
cl<-data.table(time=U$end+SHIFT*3600,org=pmax(num(U$org),0),so4=pmax(num(U$so4),0),no3=pmax(num(U$no3),0))[,day:=as.IDate(time)][!is.na(org)&!is.na(so4)&!is.na(no3),.(nc=.N,org=mean(org),so4=mean(so4),no3=mean(no3)),by=day][nc>=18]
kap<-function(org,so4,no3){v<-cbind(org/1.4,so4*132.14/96.06/1.77,no3*80.04/62/1.72); as.vector(v%*%c(.15,.5,.6)/rowSums(v))}
b<-days(A[,.(time,pa,ref,rh,temp)],HL$time); dl<-fold(merge(b$d,cl,by="day")[org+so4+no3>.2]); hl<-b$h[day%in%dl$day]
SITES<-list(London=site("London",dl,hl$day,XL[hl$row,],DL,hl$rh,hl$temp,median(kap(dl$org,dl$so4,dl$no3))))
# ---- Manchester on the same terms
MA<-fread(file.path(MAN,"hourly_air.csv")); MA[,time:=as.POSIXct(time,tz="UTC")]; W<-fread(lf("manchester_pa_weather.csv")); W[,time:=as.POSIXct(time,tz="UTC")]; MA<-merge(MA[,.(time,pa=pa_med,ref=`PM2.5`)],W[,.(time,rh=pa_rh,temp=pa_temp)],by="time")
S1<-gz(file.path(MAN,"smps_hourly.csv.gz")); S1[,time:=as.POSIXct(time,tz="UTC")]; S1<-S1[n>=9]; mc<-grep("^d[0-9]",names(S1),value=TRUE); for(v in mc) set(S1,which(is.na(S1[[v]])),v,0); DM<-as.numeric(sub("d","",mc))/1000; XM<-as.matrix(S1[,..mc])/64   # empty size bins lie outside the range measured that month: sums cover the measured range
MC<-fread(file.path(MAN,"manchester_composition_daily.csv")); MC[,day:=as.IDate(date)]; MC<-MC[n_acsm_h>=18&!is.na(Org)&!is.na(SO4)&!is.na(NO3),.(day,org=pmax(Org,0),so4=pmax(SO4,0),no3=pmax(NO3,0))]
b<-days(MA,S1$time); dm<-fold(merge(b$d,MC,by="day")[org+so4+no3>.2]); hm<-b$h[day%in%dm$day]; SITES$Manchester<-site("Manchester",dm,hm$day,XM[hm$row,],DM,hm$rh,hm$temp,.267)
# ---- ASCENT: daily table of the London scripts (corrected humidity), hourly sizes and housing weather for 518 of its 533 days
AS<-fread(lf("ascent_tables/ascent_daily.csv")); AS[,`:=`(rh2=rh^2,lpa=log(pa),lref=log(ref),B=log(pa/ref))]; XA<-gz(ASB); XA[,day:=as.integer(as.IDate(day))]; bins<-grep("^dN_",names(XA),value=TRUE); DA<-as.numeric(sub("dN_","",bins))
ASN<-c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb"); NDAY<-AS[,.N,by=site]
for(s0 in names(ASN)){x<-XA[site==s0]; M<-as.matrix(x[,..bins]); ok<-rowSums(is.na(M))==0&!is.na(x$housing_rh)&!is.na(x$housing_temp_c); x<-x[ok]; M<-M[ok,,drop=FALSE]; d<-AS[site==s0&day%in%x[,.N,by=day][N>=18]$day]
  same<-x[!is.na(reference_ug_m3),.(n=.N,pa_sizes=mean(pa_cf1_ug_m3),ref_sizes=mean(reference_ug_m3)),by=day]; d[same,`:=`(n_same=i.n,pa_sizes=i.pa_sizes,ref_sizes=i.ref_sizes),on="day"]; stopifnot(d$n_same>=18); setorder(d,day)
  SITES[[ASN[[s0]]]]<-site(ASN[[s0]],d,x$day,M,DA,x$housing_rh,x$housing_temp_c,median(kap(1-d$sulf-d$nitr,d$sulf,d$nitr)))}        # kappa: sulfate and nitrate shares, the rest taken as organic
AN<-unname(ASN); UK<-c("London","Manchester")
cat("== 1. Sites\n"); print(rbindlist(lapply(SITES,function(s) data.table(site=s$name,days=nrow(s$d),months=uniqueN(s$d$mon),kappa=round(s$kappa,3),median_growth=s$growth,growth_p95=s$growth95))))
# ---- checks against the existing tables, before anything else is read
L4<-fread(lf("london_composition_daily.csv")); stopifnot(nrow(L4)==nrow(dl),all(as.IDate(L4$day)==dl$day),max(abs(log(L4$R_fig5)-SITES$London$LR[,JA]))<1e-9,max(abs(log(L4$R_fig5_noatt)-SITES$London$LR[,JB]))<1e-9)
for(s0 in names(ASN)){s<-SITES[[ASN[[s0]]]]; cat("ASCENT",s0,": days",nrow(s$d),"of",NDAY[site==s0]$N,"; ln R (Figure 5) against the daily table, largest difference",signif(max(abs(s$LR[,JA]-log(s$d$R_fig5))),2),"; no attenuation",signif(max(abs(s$LR[,JB]-log(s$d$R_fig5_noatt))),2),"\n")}
# common centring of the optical terms, so that fits pooled over sites are well conditioned
cq<-colMeans(do.call(rbind,lapply(SITES,`[[`,"Q"))); cr<-colMeans(do.call(rbind,lapply(SITES,`[[`,"LR"))); for(n in names(SITES)){SITES[[n]]$Q<-sweep(SITES[[n]]$Q,2,cq); SITES[[n]]$LR<-sweep(SITES[[n]]$LR,2,cr)}
# daily averages over the hours with sizes. ALLH: the same sites with averages over all valid hours, only for the checks in section 2
ALLH<-SITES; for(n in names(SITES)){d<-copy(SITES[[n]]$d); cat(sprintf("%-14s PurpleAir over hours with sizes / all valid hours, ln: mean %7.4f, largest %6.4f;  reference: mean %7.4f, largest %6.4f\n",n,mean(log(d$pa_sizes/d$pa)),max(abs(log(d$pa_sizes/d$pa))),mean(log(d$ref_sizes/d$ref)),max(abs(log(d$ref_sizes/d$ref)))))
  d[,`:=`(pa=pa_sizes,ref=ref_sizes)][,`:=`(lpa=log(pa),lref=log(ref),B=log(pa/ref))]; SITES[[n]]$d<-d}
# ---- fitting
Zof<-function(d) cbind(1,d$rh,d$rh2,d$temp/10)
wfit<-function(X,y,w,Xn){Xw<-X*w; Xn%*%solve(crossprod(Xw,X),crossprod(Xw,y))}
# residual sum of squares of ln(PurpleAir) on weather and ln(signal), for each candidate signal, weights w
pick<-function(Z,w,Q,y,cand){Zw<-Z*w; Zi<-solve(crossprod(Zw,Z)); Qc<-Q[,cand,drop=FALSE]; ZQ<-crossprod(Zw,Qc); Zy<-crossprod(Zw,y); rqq<-colSums(w*Qc^2)-colSums(ZQ*(Zi%*%ZQ)); rqy<-colSums(w*Qc*y)-as.vector(crossprod(ZQ,Zi%*%Zy)); sum(w*y^2)-sum(Zy*(Zi%*%Zy))-rqy^2/rqq}
ROWS<-c("M1","A","B","C","D","E","E0"); counts<-function(g,n) tabulate(unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE),n)
# local: months excluded in turn; returns (1+nb) x 21: R2 of ln PurpleAir, R2 of bias, calibration MAE, for the 7 rows; first line = the data as they are
local1<-function(s,seed,nb=NB){d<-s$d; n<-nrow(d); Z<-Zof(d); y<-d$lpa; mon<-d$mon; ms<-unique(mon); g<-split(seq_len(n),d$wk); Xb<-cbind(Z,d$lref); Xc<-cbind(Z,y); mid<-NULL
  one<-function(k,keep=FALSE){P<-matrix(0,n,21); for(h in ms){te<-mon==h; if(!any(k[te]>0)) next; w<-k*(!te); jE<-CE[which.min(pick(Z,w,s$Q,y,CE))]; jE0<-CE0[which.min(pick(Z,w,s$Q,y,CE0))]; v<-c(JA,JB,JC,JD,jE,jE0)
      if(keep) mid<<-rbind(mid,data.table(site=s$name,excluded_month=h,E=MID[jE],E0=MID[jE0]))
      P[te,1]<-wfit(Z,y,w,Z[te,,drop=FALSE]); P[te,8]<-wfit(Xb,d$B,w,Xb[te,,drop=FALSE]); P[te,15]<-wfit(Xc,d$lref,w,Xc[te,,drop=FALSE])
      for(i in 1:6){j<-v[i]; X1<-cbind(Z,s$Q[,j]); X2<-cbind(Xb,s$LR[,j]); X3<-cbind(Xc,s$LR[,j]); P[te,1+i]<-wfit(X1,y,w,X1[te,,drop=FALSE]); P[te,8+i]<-wfit(X2,d$B,w,X2[te,,drop=FALSE]); P[te,15+i]<-wfit(X3,d$lref,w,X3[te,,drop=FALSE])}}
    kk<-k/sum(k); r2<-function(P,t) 1-colSums(kk*(P-t)^2)/sum(kk*(t-sum(kk*t))^2); c(r2(P[,1:7],y),r2(P[,8:14],d$B),colSums(kk*abs(exp(P[,15:21])-d$ref)))}
  o<-one(rep(1,n),TRUE); set.seed(seed); list(R=rbind(o,if(nb) t(vapply(seq_len(nb),function(b) one(counts(g,n)),numeric(21)))),mid=mid)}
# transfer: fitted at the training sites (equal weight each), applied unchanged; returns (1+nb) x 9: MAE for the 7 rows, midpoints chosen for E and E0
transfer1<-function(tr,te,seed,nb=NB,ST=SITES){TR<-ST[tr]; t0<-ST[[te]]; Xc<-do.call(rbind,lapply(TR,function(s) cbind(Zof(s$d),s$d$lpa))); LRa<-do.call(rbind,lapply(TR,`[[`,"LR")); yy<-unlist(lapply(TR,function(s) s$d$lref)); Xt<-cbind(Zof(t0$d),t0$d$lpa)
  ZT<-lapply(TR,function(s) Zof(s$d)); G<-lapply(TR,function(s) split(seq_len(nrow(s$d)),s$d$wk)); gt<-split(seq_len(nrow(t0$d)),t0$d$wk); nt<-nrow(t0$d)
  one<-function(K,kt){rel<-function(cand) rowMeans(matrix(sapply(seq_along(TR),function(i){r<-pick(ZT[[i]],K[[i]],TR[[i]]$Q,TR[[i]]$d$lpa,cand); r/r[1]}),ncol=length(TR))); jE<-CE[which.min(rel(CE))]; jE0<-CE0[which.min(rel(CE0))]; v<-c(JA,JB,JC,JD,jE,jE0)
    w<-unlist(lapply(K,function(k) k/sum(k))); p<-matrix(0,nt,7); p[,1]<-wfit(Xc,yy,w,Xt); for(i in 1:6) p[,1+i]<-wfit(cbind(Xc,LRa[,v[i]]),yy,w,cbind(Xt,t0$LR[,v[i]])); c(colSums(kt/sum(kt)*abs(exp(p)-t0$d$ref)),MID[jE],MID[jE0])}
  o<-one(lapply(TR,function(s) rep(1,nrow(s$d))),rep(1,nt)); set.seed(seed); rbind(o,if(nb) t(vapply(seq_len(nb),function(b) one(lapply(seq_along(TR),function(i) counts(G[[i]],nrow(TR[[i]]$d))),counts(gt,nt)),numeric(9))))}
TRS<-c(lapply(AN,function(s) list(tr=setdiff(AN,s),te=s,name=paste("ASCENT: other two stations to",s))),list(list(tr=AN,te="London",name="ASCENT to London"),list(tr=AN,te="Manchester",name="ASCENT to Manchester"),
  list(tr="Manchester",te="London",name="Manchester to London"),list(tr="London",te="Manchester",name="London to Manchester")))
JOBS<-c(lapply(seq_along(SITES),function(i) list(kind="local",i=i)),lapply(seq_along(TRS),function(i) list(kind="transfer",i=i)))
RES<-mclapply(JOBS,function(j) if(j$kind=="local") local1(SITES[[j$i]],100+j$i) else transfer1(TRS[[j$i]]$tr,TRS[[j$i]]$te,200+j$i),mc.cores=CORES); bad<-vapply(RES,inherits,TRUE,"try-error"); if(any(bad)) stop(RES[[which(bad)[1]]])
LOC<-setNames(lapply(RES[seq_along(SITES)],`[[`,"R"),names(SITES)); TRA<-setNames(RES[-seq_along(SITES)],sapply(TRS,`[[`,"name")); MIDS<-rbindlist(lapply(RES[seq_along(SITES)],`[[`,"mid"))
LOC[["ASCENT, mean of three stations"]]<-Reduce(`+`,LOC[AN])/3; TRA[["ASCENT: each station from the other two, mean"]]<-Reduce(`+`,TRA[1:3])/3
# ---- tables: value, change from M1 and from row A with refitted 95% intervals
LAB<-c(M1="M1: no optical term",A="A: default optical model",B="B: no additional attenuation",C="C: growth",D="D: growth, no additional attenuation",E="E: estimated attenuation, with growth",E0="E0: estimated attenuation, sizes as reported")
qn<-function(x) unname(quantile(x,c(.025,.975),na.rm=TRUE))
tab<-function(M,cols,what,place){v<-M[1,cols]; b<-M[-1,cols,drop=FALSE]; d1<-apply(b-b[,1],2,qn); dA<-apply(b-b[,2],2,qn); data.table(place=place,measure=what,row=LAB,value=v,change_from_M1=v-v[1],M1_lo=d1[1,],M1_hi=d1[2,],change_from_A=v-v[2],A_lo=dA[1,],A_hi=dA[2,])}
TL<-rbindlist(lapply(names(LOC),function(n) rbind(tab(LOC[[n]],1:7,"R2, ln PurpleAir",n),tab(LOC[[n]],8:14,"R2, bias",n),tab(LOC[[n]],15:21,"MAE, local calibration",n))))
TL[measure=="R2, ln PurpleAir"&row==LAB[1],row:="Weather alone"]; TT<-rbindlist(lapply(names(TRA),function(n) tab(TRA[[n]],1:7,"MAE, transferred calibration",n)))
TM<-rbind(MIDS[,.(test="local, months excluded",midpoint_E=paste(sort(unique(fifelse(is.na(E),"none",sprintf("%.3f",E)))),collapse=" "),midpoint_E0=paste(sort(unique(fifelse(is.na(E0),"none",sprintf("%.3f",E0)))),collapse=" ")),by=.(place=site)],
  rbindlist(lapply(names(TRA)[seq_along(TRS)],function(n) data.table(place=n,test="transfer",midpoint_E=fifelse(is.na(TRA[[n]][1,8]),"none",sprintf("%.3f",TRA[[n]][1,8])),midpoint_E0=fifelse(is.na(TRA[[n]][1,9]),"none",sprintf("%.3f",TRA[[n]][1,9]))))))
r6<-function(x) x[,lapply(.SD,function(z) if(is.double(z)) signif(z,5) else z)]; fwrite(r6(TL),file.path(OUT,"local_results.csv")); fwrite(r6(TT),file.path(OUT,"transfer_results.csv")); fwrite(TM,file.path(OUT,"midpoints_chosen.csv")); fwrite(MIDS,file.path(OUT,"midpoints_by_excluded_month.csv"))
sh<-function(x) print(x[,lapply(.SD,function(z) if(is.double(z)) round(z,3) else z)],nrows=300)
# ---- with averages over all valid hours, row A must reproduce the size-augmented model (M2) of the London scripts
LA<-lapply(ALLH[UK],function(s) local1(s,1,0)$R); TA<-setNames(lapply(TRS[4:7],function(z) transfer1(z$tr,z$te,1,0,ALLH)),sapply(TRS[4:7],`[[`,"name"))
W4<-fread(lf("london_composition_models.csv")); T4<-fread(lf("london_transfer.csv")); A6<-fread(lf("ascent_to_uk.csv")); chk<-function(x,y,what){cat(sprintf("%-58s %8.4f %8.4f\n",what,x,y)); x-y}
cat("\n== 2. Checks with averages over all valid hours: this script, existing table\n"); e<-c(
  chk(LA$London[1,15],W4[case=="London, main"&model=="M1"]$MAE,"London local M1 MAE"),chk(LA$London[1,16],W4[case=="London, main"&model=="M2"]$MAE,"London local M2 (row A) MAE"),chk(LA$London[1,9],W4[case=="London, main"&model=="M2"]$R2_bias,"London M2 bias R2"),
  chk(LA$London[1,17],W4[case=="London, no attenuation below 0.30 um"&model=="M2"]$MAE,"London local M2, no attenuation (row B)"),chk(LA$Manchester[1,15],W4[case=="Manchester, same terms"&model=="M1"]$MAE,"Manchester local M1 MAE"),
  chk(LA$Manchester[1,16],W4[case=="Manchester, same terms"&model=="M2"]$MAE,"Manchester local M2 (row A) MAE"),chk(LA$Manchester[1,9],W4[case=="Manchester, same terms"&model=="M2"]$R2_bias,"Manchester M2 bias R2"),
  chk(TA[["Manchester to London"]][1,2],T4[case=="Manchester to London"&model=="M2"]$MAE,"Manchester to London M2"),chk(TA[["London to Manchester"]][1,2],T4[case=="London to Manchester"&model=="M2"]$MAE,"London to Manchester M2"),
  chk(TA[["Manchester to London"]][1,3],T4[case=="Manchester to London, R_fig5_noatt"&model=="M2"]$MAE,"Manchester to London M2, no attenuation")); stopifnot(abs(e)<1e-6)
cat("ASCENT to the UK uses 518 of the 533 days here, so these differ slightly:\n"); for(u in UK){chk(TA[[paste("ASCENT to",u)]][1,1],A6[case==paste("ASCENT to",u)&model=="M1"]$MAE,paste("ASCENT to",u,"M1")); chk(TA[[paste("ASCENT to",u)]][1,2],A6[case==paste("ASCENT to",u)&model=="M2"]$MAE,paste("ASCENT to",u,"M2"))}
cat("\n== 3. Local, months excluded\n"); sh(TL); cat("\n== 4. Transfer\n"); sh(TT); cat("\n== 5. Midpoints chosen from training data (um)\n"); print(TM)
