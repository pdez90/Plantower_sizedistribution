# ---- part 1
source("manchester_shared_composition.R")   # data, optics, K, mapfor(), sigrow(), vol(), run_models()
t0<-Sys.time(); HM<-run_models(K,"main"); print(Sys.time()-t0); cat("hours",nrow(HM),"days",uniqueN(HM$day),"response curves computed",length(ls(RC)),"\n")
cat("growth factor quantiles:",round(quantile(HM$gf,c(.05,.5,.95)),2),"\n")

# ---- part 3
vars<-setdiff(names(HM),c("time","day","nh","row","n","k","kappa","gf"))
dayagg<-function(Hc){d<-Hc[,lapply(.SD,mean),by=day,.SDcols=vars]; d[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2)]; setorder(d,day); d}
dm<-dayagg(HM); y<-log(dm$pa); cat("days",nrow(dm),"months",uniqueN(dm$mon),"\n")
P<-c(`A reported, 1.52`="A_S5",`A2 converted to 1.52`="A2_S5",`B daily index`="B_S5",`C plus water`="C_S5",`D plus absorption`="D_S5",`D index and absorption, no water`="Dd_S5")
E<-list(); for(nm in names(P)) for(tf in c("S5","S16")){v<-sub("S5",tf,P[[nm]]); x<-copy(dm); x[,q:=log(get(v))]; E[[v]]<-lomo(x,y,c("q",met))}
for(v in c("A_V","A2_V","B_V","D_V","A_V25")){x<-copy(dm); x[,q:=log(get(v))]; E[[v]]<-lomo(x,y,c("q",met))}
E$weather<-lomo(dm,y,met); w<-wkdraw(dm)
tab<-rbindlist(lapply(names(P),function(nm){a<-P[[nm]]; b<-sub("S5","S16",a); data.table(model=nm,R2_fig5=r2(E[[a]],y),rmse_fig5=rm(E[[a]]),R2_eq16=r2(E[[b]],y),rmse_eq16=rm(E[[b]]))}))
tab[,R2_fine_volume:=c(r2(E$A_V,y),r2(E$A2_V,y),r2(E$B_V,y),r2(E$B_V,y),r2(E$D_V,y),r2(E$D_V,y))]
print(tab[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)]); cat("weather only R2",round(r2(E$weather,y),3)," total volume below 2.5:",round(r2(E$A_V25,y),3),"\n")
dif<-function(a,b,lab){bt<-vapply(w,function(i) rm(E[[a]][i])-rm(E[[b]][i]),0); data.table(comparison=lab,rmse_diff=rm(E[[a]])-rm(E[[b]]),lo=quantile(bt,.025),hi=quantile(bt,.975),R2_diff=r2(E[[a]],y)-r2(E[[b]],y))}
DF<-rbind(dif("B_S5","A2_S5","B minus A2 (daily index vs fixed conversion), Figure 5"),dif("C_S5","B_S5","C minus B (water), Figure 5"),dif("D_S5","C_S5","D minus C (absorption), Figure 5"),dif("D_S5","A2_S5","D minus A2, Figure 5"),
 dif("B_S16","A2_S16","B minus A2, Equation 16"),dif("C_S16","B_S16","C minus B, Equation 16"),dif("D_S16","C_S16","D minus C, Equation 16"),dif("A2_V","A2_S5","fine volume minus A2 signal"),dif("B_V","D_S5","fine volume minus D signal"),dif("B_V","C_S16","fine volume minus C, Equation 16"))
print(DF[,lapply(.SD,function(z) if(is.numeric(z)) signif(z,3) else z)])
cat("\nslopes on ln(predictor):\n"); for(v in c("A_S5","A2_S5","B_S5","C_S5","D_S5","A2_V")) cat(v,round(coef(lm(y~log(dm[[v]])+rh+rh2+temp,dm))[2],3)," sd of ln predictor",round(sd(log(dm[[v]])),3),"\n")
cat("\nby period (R2):\n"); dm[,per:=fifelse(day<=as.IDate("2020-08-31"),"to Aug 2020",fifelse(day<=as.IDate("2021-08-31"),"Sep 2020 to Aug 2021","from Sep 2021"))]
print(dm[,.(days=.N,A=round(r2(E$A_S5[.I],y[.I]),3),A2=round(r2(E$A2_S5[.I],y[.I]),3),B=round(r2(E$B_S5[.I],y[.I]),3),C=round(r2(E$C_S5[.I],y[.I]),3),D=round(r2(E$D_S5[.I],y[.I]),3),fine=round(r2(E$A2_V[.I],y[.I]),3)),by=per])
fwrite(tab,"manchester_composition_models.csv"); fwrite(DF,"manchester_composition_model_differences.csv")
invisible(merge(dm,K[,.(day,n,k,kappa,org,as,an,ac,bc,mass)],by="day")->DK); fwrite(DK,file.path("intermediate","composition_daily_signals_main.csv"))

# ---- part 4
kmed<-median(K$kappa); cat("fixed kappa",round(kmed,3),"\n")
run_fixed<-function(kap,tag){Hc<-copy(H); setorder(Hc,time); aw<-pmin(Hc$rh/100,.95); Hc[,gf:=round((1+kap*aw/(1-aw))^(1/3),2)]
  mA<-complex(real=1.52,imaginary=.002); DA2<-mapfor(1.52,.002)(D0)
  o<-sigrow(Hc$row,D0,mA); Hc[,`:=`(A_S5=o$S5,A_S16=o$S16,A_V=vol(row,D0))]; o<-sigrow(Hc$row,DA2,mA); Hc[,`:=`(A2_S5=o$S5,A2_S16=o$S16,A2_V=vol(row,DA2))]
  for(v in c("W_S5","W_S16","Wr_S5","Wr_S16")) Hc[,(v):=NA_real_]
  for(g in sort(unique(Hc$gf))){j<-which(Hc$gf==g); w<-1/g^3; o<-sigrow(Hc$row[j],DA2*g,mA*w+1.33*(1-w)); set(Hc,j,c("W_S5","W_S16"),list(o$S5,o$S16))
    o<-sigrow(Hc$row[j],D0*g,mA*w+1.33*(1-w)); set(Hc,j,c("Wr_S5","Wr_S16"),list(o$S5,o$S16))}
  Hc[,`:=`(A2_Vwet=A2_V*gf^3,A_Vwet=A_V*gf^3)]
  saveRDS(Hc,file.path("intermediate",paste0("fixed_kappa_hourly_signals_",tag,".rds"))); Hc}
t0<-Sys.time(); HF<-run_fixed(kmed,"median"); print(Sys.time()-t0)
vars<-setdiff(names(HF),c("time","day","nh","row","gf")); df<-dayagg(HF); yf<-log(df$pa); wf<-wkdraw(df); EF<-list()
for(v in c("A_S5","A_S16","A2_S5","A2_S16","W_S5","W_S16","Wr_S5","Wr_S16","A_V","A2_V","A2_Vwet","A_Vwet")){x<-copy(df);x[,q:=log(get(v))];EF[[v]]<-lomo(x,yf,c("q",met))}
cat("\nAll 815 days, fixed kappa: R2 and RMSE\n"); print(data.table(predictor=names(EF),R2=round(sapply(EF,r2,y=yf),3),rmse=round(sapply(EF,rm),3)))
dF<-function(a,b){bt<-vapply(wf,function(i) rm(EF[[a]][i])-rm(EF[[b]][i]),0); c(diff=rm(EF[[a]])-rm(EF[[b]]),quantile(bt,c(.025,.975)))}
cat("W minus A2 (Fig 5):",signif(dF("W_S5","A2_S5"),3),"\nfine volume (converted) minus W (Fig 5):",signif(dF("A2_V","W_S5"),3),"\nfine volume minus W (Eq 16):",signif(dF("A2_V","W_S16"),3),"\nwet fine volume minus dry fine volume:",signif(dF("A2_Vwet","A2_V"),3),"\n")
# same 471 days: fixed vs daily composition
i<-df$day%in%dm$day; e<-function(v) lomo({x<-copy(df[i]);x[,q:=log(get(v))];x},yf[i],c("q",met)); eW<-e("W_S5"); eW16<-e("W_S16")
cat("\n471 composition days: water with fixed composition R2",round(r2(eW,yf[i]),3),"(Eq16",round(r2(eW16,yf[i]),3),"); with daily composition (C)",round(r2(E$C_S5,y),3),"; plus absorption (D)",round(r2(E$D_S5,y),3),"\n")
bt<-vapply(w,function(j) rm(E$C_S5[j])-rm(eW[j]),0); cat("C minus fixed-composition water, RMSE:",signif(rm(E$C_S5)-rm(eW),3),signif(quantile(bt,c(.025,.975)),3),"\n")
bt<-vapply(w,function(j) rm(E$D_S5[j])-rm(eW[j]),0); cat("D minus fixed-composition water, RMSE:",signif(rm(E$D_S5)-rm(eW),3),signif(quantile(bt,c(.025,.975)),3),"\n")
fwrite(data.table(predictor=names(EF),R2=sapply(EF,r2,y=yf),rmse=sapply(EF,rm)),"manchester_water_fixed_composition.csv")

# ---- fine volume and the models by dominant component (rewritten 26 December 2026: the cell that first made this table
# ended in an error after writing it and was left out of the export; these lines reproduce the saved table exactly)
pos<-function(v) pmax(v,0); T<-merge(dm[,.(day,ref)],C[,.(day,Org,SO4,NO3,Chl,BC,Ca_PM25,Fe_PM25,Ca_PM10,Fe_PM10)],by="day",all.x=TRUE); setorder(T,day); stopifnot(identical(T$day,dm$day))
T[,`:=`(mAN=pos(NO3)*80.04/62,mAS=pos(SO4)*132.14/96.06,mAC=pos(Chl)*53.49/35.45,mOrg=pos(Org),mBC=pos(BC))]; T[,tot:=mAN+mAS+mAC+mOrg+mBC]
T[,`:=`(sAN=mAN/tot,sAS=mAS/tot,sOrg=mOrg/tot,sBC=mBC/tot)]; big<-c("org","an","as")[max.col(as.matrix(T[,.(mOrg,mAN,mAS)]))]
st<-function(i,lab){i<-which(i); f<-function(e,p){z<-data.table(r2(e[i],y[i]),mean(e[i]),rm(e[i])); setnames(z,paste0(p,c("_R2","_meanresid","_rmse"))); z}
  cbind(data.table(class=lab,days=length(i)),f(E$A_V,"fineV"),f(E$A2_V,"fineVconv"),f(E$D_S5,"modelD"),f(E$A2_S5,"modelA2"))}
top<-function(s) !is.na(s)&s>=quantile(s,.8,na.rm=TRUE)
res<-rbind(st(rep(TRUE,nrow(T)),"all days"),st(big=="org","organics largest"),st(big=="an","nitrate largest"),st(big=="as","sulfate largest"),
  st(top(T$sAN),"nitrate share, top fifth"),st(top(T$sAS),"sulfate share, top fifth"),st(top(T$sOrg),"organic share, top fifth"),st(top(T$sBC),"black carbon share, top fifth"),
  st(top((T$Ca_PM25+T$Fe_PM25)/T$ref),"calcium + iron share (PM2.5), top fifth"),st(top((T$Ca_PM10+T$Fe_PM10)/T$ref),"calcium + iron share (PM10), top fifth"))
fwrite(res,"manchester_fine_volume_by_aerosol_type.csv")
# fine volume with composition shares and their interactions (printed only; reconstructed, so the printed value may differ slightly from the report)
zs<-function(v) as.numeric(scale(v)); x1<-copy(dm); x1[,`:=`(lv=log(A_V),zAN=zs(T$sAN),zAS=zs(T$sAS),zBC=zs(T$sBC))]; x1[,`:=`(i1=lv*zAN,i2=lv*zAS,i3=lv*zBC)]
xs<-c("lv","zAN","zAS","zBC","i1","i2","i3",met); e1<-lomo(x1,y,xs)

# ---- part 6
cat("NA in e1:",sum(is.na(e1))," rows",nrow(x1),length(y),"\n"); xs<-c("lv","zAN","zAS","zBC","i1","i2","i3",met); cat("NA by column:",sapply(x1[,..xs],function(v) sum(is.na(v))),"\n")
x1<-as.data.table(x1); e1<-lomo(x1,y,xs); bt<-vapply(w,function(j) rm(e1[j])-rm(E$A_V[j]),0)
cat("months left out: R2 fine volume",round(r2(E$A_V,y),4),"; with composition shares and interactions",round(r2(e1,y),4),"; RMSE difference",signif(rm(e1)-rm(E$A_V),3),signif(quantile(bt,c(.025,.975),na.rm=TRUE),3),"\n")
cat("residual of fine-volume model vs shares (correlations):",round(sapply(T[,.(sAN,sAS,sOrg,sBC)],function(v) cor(v,E$A_V)),3),"\n")
print(res[,.(class,days,fineV_R2=round(fineV_R2,3),fineV_meanresid=round(fineV_meanresid,3),modelD_R2=round(modelD_R2,3),modelA2_R2=round(modelA2_R2,3))])

# ---- part 7
P<-function(x) print(as.data.table(x)[,lapply(.SD,function(z) if(is.numeric(z)) signif(z,3) else z)])
w<-wkdraw(dm); bt<-vapply(w,function(j) rm(e1[j])-rm(E$A_V[j]),0); cat("fine volume with composition interactions minus fine volume alone, RMSE:",signif(rm(e1)-rm(E$A_V),3),signif(quantile(bt,c(.025,.975)),3),"\n")
S1<-rd("smps_hourly.csv.gz"); sc<-grep("^d[0-9]",names(S1),value=TRUE); Ds<-as.numeric(sub("d","",sc))/1000; XS<-as.matrix(S1[,..sc])/64
perf<-function(x) fifelse(x<=as.IDate("2020-08-31"),"to Aug 2020",fifelse(x<=as.IDate("2021-08-31"),"Sep 2020 to Aug 2021","from Sep 2021"))
cat("\n== 8. FIDAS / SMPS by size range and date\n")
hh<-merge(data.table(time=F1$time,nf=F1$n,i=seq_len(nrow(F1))),data.table(time=S1$time,ns=S1$n,j=seq_len(nrow(S1))),by="time")[nf>=45&ns>=9]; invisible(hh[,day:=as.IDate(time)])
rg<-list(c(.20,.30),c(.30,.40),c(.40,.56)); for(k in 1:3){a<-rg[[k]]; kf<-D0>=a[1]&D0<a[2]; ks<-Ds>=a[1]&Ds<a[2]
  set(hh,j=paste0("fn",k),value=rowSums(XF[hh$i,kf,drop=FALSE])); set(hh,j=paste0("sn",k),value=rowSums(XS[hh$j,ks,drop=FALSE])); set(hh,j=paste0("fv",k),value=as.vector(XF[hh$i,kf,drop=FALSE]%*%D0[kf]^3)); set(hh,j=paste0("sv",k),value=as.vector(XS[hh$j,ks,drop=FALSE]%*%Ds[ks]^3))}
rd_<-hh[,c(.(nh=.N),lapply(.SD,mean)),by=day,.SDcols=patterns("^[fs][nv][1-3]$")][nh>=12]; for(k in 1:3){set(rd_,j=paste0("N",k),value=rd_[[paste0("fn",k)]]/rd_[[paste0("sn",k)]]); set(rd_,j=paste0("V",k),value=rd_[[paste0("fv",k)]]/rd_[[paste0("sv",k)]])}
RD<-rd_[,.(day,nh,N_020_030=N1,N_030_040=N2,N_040_056=N3,V_020_030=V1,V_030_040=V2,V_040_056=V3)]; fwrite(RD,"manchester_fidas_smps_daily_ratio.csv"); cat("days with both instruments (12+ h):",nrow(RD),"\n")
cat("monthly median FIDAS/SMPS number ratio by range, with the diameter and count factors from the shape alignment (0.25 to 0.55 um)\n")
sgrid<-seq(.6,1.6,by=.005)
fit<-function(fm,sm,lo,hi){jj<-which(Ds>=lo&Ds<=hi);ok<-fm>0&D0>=.19
  ob<-sapply(sgrid,function(s){q<-Ds[jj]/s; if(min(q)<min(D0[ok])) return(NA); r<-log(sm[jj])-approx(log(D0[ok]),log(fm[ok]),log(q))$y; mean((r-mean(r))^2)})
  k<-which.min(ob); s<-sgrid[k]; q<-Ds[jj]/s; r<-log(sm[jj])-approx(log(D0[ok]),log(fm[ok]),log(q))$y; c(s=s,count=exp(mean(r)))}
invisible(hh[,mon:=format(day,"%Y-%m")]); MM<-rbindlist(lapply(sort(unique(hh$mon)),function(m){z<-hh[mon==m]; if(nrow(z)<100) return(NULL); a<-fit(colMeans(XF[z$i,,drop=FALSE])*32,colMeans(XS[z$j,,drop=FALSE])*64,.25,.55)
  x<-RD[format(day,"%Y-%m")==m]; data.table(month=m,hours=nrow(z),N_020_030=median(x$N_020_030),N_030_040=median(x$N_030_040),N_040_056=median(x$N_040_056),V_020_056=median((rd_[day%in%x$day,fv1+fv2+fv3])/(rd_[day%in%x$day,sv1+sv2+sv3])),diameter_factor=a["s"],smps_over_fidas_count=a["count"])}))
P(MM); fwrite(MM,"manchester_fidas_smps_by_month.csv")
ev<-c(`2020-03-18 FIDAS audit`="2020-03-18",`2020-05-26 SMPS 300 nm latex check`="2020-05-26",`2020-10-02 FIDAS audit`="2020-10-02",`2021-02-10 CPC intercomparison starts`="2021-02-10",`2021-03-30 FIDAS audit`="2021-03-30",`2021-06-24 SMPS 200 and 300 nm latex checks`="2021-06-24",`2021-09-16 CPC intercomparison starts`="2021-09-16",`2021-10-27 CPC switch and FIDAS audit`="2021-10-27",`2021-11-10 SMPS interruption starts`="2021-11-10",`2021-12-09 SMPS interruption ends`="2021-12-09",`2022-05-04 FIDAS audit and filter`="2022-05-04")
ST<-rbindlist(lapply(names(ev),function(nm){d0<-as.IDate(ev[[nm]]); b<-RD[day>=d0-30&day<d0]; a<-RD[day>d0&day<=d0+30]; data.table(event=nm,days_before=nrow(b),days_after=nrow(a),N_020_030=median(a$N_020_030)/median(b$N_020_030),N_030_040=median(a$N_030_040)/median(b$N_030_040),N_040_056=median(a$N_040_056)/median(b$N_040_056))}))
cat("\nstep at each documented date: median of the 30 days after over the 30 days before (1 = no change)\n"); P(ST); fwrite(ST,"manchester_fidas_smps_steps.csv")
cat("\nlargest 30-day steps at ANY date (number ratio 0.30 to 0.40), for comparison:\n"); dd<-seq(min(RD$day)+30,max(RD$day)-30,by=7); sx<-sapply(dd,function(d0){b<-RD[day>=d0-30&day<d0];a<-RD[day>d0&day<=d0+30]; if(nrow(a)<10|nrow(b)<10) NA else median(a$N_030_040)/median(b$N_030_040)}); o<-order(abs(log(sx)),decreasing=TRUE)[1:8]; print(data.table(date=as.IDate(dd[o]),step=round(sx[o],2)))
cat("\nSMPS interruption window:\n"); wn<-function(a,b,lab){x<-RD[day>=as.IDate(a)&day<=as.IDate(b)]; data.table(window=lab,days=nrow(x),N_020_030=median(x$N_020_030),N_030_040=median(x$N_030_040),N_040_056=median(x$N_040_056))}
P(rbind(wn("2021-09-16","2021-10-26","16 Sep to 26 Oct 2021"),wn("2021-10-27","2021-11-09","27 Oct to 9 Nov 2021"),wn("2021-11-10","2021-12-09","10 Nov to 9 Dec 2021"),wn("2021-12-10","2022-01-09","10 Dec 2021 to 9 Jan 2022")))
# ---------- generic daily builder
dly<-function(X,need_smps=FALSE){h<-merge(air[,.(time,pa=pa_med,ref,rh,temp)],X,by="time"); h<-h[complete.cases(h)]; invisible(h[,day:=as.IDate(time)])
  d<-h[,c(.(nh=.N),lapply(.SD,mean)),by=day,.SDcols=setdiff(names(h),c("time","day"))][nh>=18]; invisible(d[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2)]); setorder(d,day); d}
okF<-F1$n>=45
predF<-function(Tfs,map=identity){D<-map(D0); q<-qsca(D)*pi/4*D^2; k<-D<2.5; o<-data.table(time=F1$time,V=as.vector(XF[,D<.5,drop=FALSE]%*%(pi/6*D[D<.5]^3))); for(nm in names(Tfs)) o[[nm]]<-as.vector(XF[,k,drop=FALSE]%*%(q*Tfs[[nm]](D))[k]); o[okF]}
predH<-function(Tfs){ks<-Ds<.453; kf<-D0>=.453&D0<2.5; qs<-qsca(Ds)*pi/4*Ds^2; qf<-qsca(D0)*pi/4*D0^2
  a<-data.table(time=S1$time,V=as.vector(XS[,ks,drop=FALSE]%*%(pi/6*Ds[ks]^3))); for(nm in names(Tfs)) a[[nm]]<-as.vector(XS[,ks,drop=FALSE]%*%(qs*Tfs[[nm]](Ds))[ks]); a<-a[S1$n>=9]
  b<-data.table(time=F1$time,Vf=as.vector(XF[,D0>=.453&D0<.5,drop=FALSE]%*%(pi/6*D0[D0>=.453&D0<.5]^3))); for(nm in names(Tfs)) b[[paste0(nm,"_f")]]<-as.vector(XF[,kf,drop=FALSE]%*%(qf*Tfs[[nm]](D0))[kf]); b<-b[okF]
  x<-merge(a,b,by="time"); invisible(x[,V:=V+Vf]); for(nm in names(Tfs)) x[[nm]]<-x[[nm]]+x[[paste0(nm,"_f")]]; x[,c("time","V",names(Tfs)),with=FALSE]}
al<-c(0,.25,.5,1,2); TA<-lapply(al,function(a) function(d) Sf(d)*Pf(d)^a); names(TA)<-paste0("a",al); TA$eq16<-T16
mapA2<-mapfor(1.52,.002); DH<-dly(predH(TA))
SETS<-list(`FIDAS as reported, 815 days`=dly(predF(TA)),`FIDAS converted to 1.52`=dly(predF(TA,mapA2)),`SMPS + FIDAS, to Aug 2020`=DH[perf(day)=="to Aug 2020"],`SMPS + FIDAS, Sep 2020 to Aug 2021`=DH[perf(day)=="Sep 2020 to Aug 2021"],`SMPS + FIDAS, from Sep 2021`=DH[perf(day)=="from Sep 2021"])
cat("\n== 9. attenuation strength: T = S x P^alpha (months left out)\n")
AT<-list(); for(nm in names(SETS)){d<-SETS[[nm]]; y<-log(d$pa); X<-lapply(names(TA),function(v) as.matrix(cbind(1,log(d[[v]]),d[,..met]))); names(X)<-names(TA)
  Ea<-sapply(names(TA),function(v){z<-copy(d);z[,q:=log(get(v))];lomo(z,y,c("q",met))}); an<-paste0("a",al)
  esel<-numeric(nrow(d)); chosen<-c(); for(m in unique(d$mon)){i<-d$mon==m; ins<-sapply(an,function(v){b<-qr.coef(qr(X[[v]][!i,,drop=FALSE]),y[!i]); mean((y[!i]-X[[v]][!i,,drop=FALSE]%*%b)^2)}); v<-an[which.min(ins)]; chosen<-c(chosen,v); esel[i]<-Ea[i,v]}
  ww<-wkdraw(d); bt<-vapply(ww,function(j) rm(Ea[j,"a1"])-rm(esel[j]),0)
  AT[[nm]]<-data.table(sizes=nm,days=nrow(d),months=uniqueN(d$mon),t(setNames(sqrt(colMeans(Ea^2)),paste0("rmse_",colnames(Ea)))),R2_a0=r2(Ea[,"a0"],y),R2_a1=r2(Ea[,"a1"],y),R2_eq16=r2(Ea[,"eq16"],y),share_months_choosing_0=mean(chosen=="a0"),rmse_a1_minus_selected=rm(Ea[,"a1"])-rm(esel),lo=quantile(bt,.025),hi=quantile(bt,.975))
  cat(nm,": alpha chosen in each month left out:"); print(table(chosen))}
AT<-rbindlist(AT); P(AT); fwrite(AT,"manchester_attenuation_strength.csv")
cat("\n== 10. does the modeled signal add to fine volume? (months left out; RMSE; negative difference = adding helps)\n")
inc<-function(d,sv,lab,set){y<-log(d$pa); z<-copy(d); invisible(z[,`:=`(lv=log(V),ls=log(get(sv)))]); eV<-lomo(z,y,c("lv",met)); eS<-lomo(z,y,c("ls",met)); eB<-lomo(z,y,c("lv","ls",met)); ww<-wkdraw(d)
  b1<-vapply(ww,function(j) rm(eB[j])-rm(eV[j]),0); b2<-vapply(ww,function(j) rm(eB[j])-rm(eS[j]),0)
  data.table(sizes=set,response=lab,days=nrow(d),R2_volume=r2(eV,y),R2_signal=r2(eS,y),R2_both=r2(eB,y),rmse_volume=rm(eV),rmse_signal=rm(eS),rmse_both=rm(eB),signal_added_to_volume=rm(eB)-rm(eV),lo1=quantile(b1,.025),hi1=quantile(b1,.975),volume_added_to_signal=rm(eB)-rm(eS),lo2=quantile(b2,.025),hi2=quantile(b2,.975))}
IN<-rbindlist(c(lapply(names(SETS),function(nm) rbind(inc(SETS[[nm]],"a1","Figure 5",nm),inc(SETS[[nm]],"eq16","Equation 16",nm),inc(SETS[[nm]],"a0","no attenuation below 0.30",nm))),
  list({z<-copy(df); invisible(z[,V:=A2_V]); rbind(inc(z,"W_S5","Figure 5 with water uptake (fixed composition)","FIDAS converted to 1.52"),inc(z,"W_S16","Equation 16 with water uptake (fixed composition)","FIDAS converted to 1.52"))})))
P(IN[,.(sizes,response,days,R2_volume,R2_signal,R2_both,signal_added_to_volume,lo1,hi1,volume_added_to_signal,lo2,hi2)]); fwrite(IN,"manchester_signal_added_to_fine_volume.csv")

# ---- part 8
suppressMessages({library(ggplot2);library(patchwork)})
mA<-complex(real=1.52,imaginary=.002); DA2<-mapfor(1.52,.002)(D0); Hx<-HF
ct<-function(g,hd=FALSE){o<-sigrow(Hx$row,DA2*g,mA); x<-copy(Hx); x[,q:=o$S5]; dx<-x[,.(q=mean(q)),by=day]; dx<-merge(df[,.(day,mon,rh,rh2,temp)],dx,by="day"); dx[,q:=log(q)]; r2(lomo(dx,yf,c("q",met)),yf)}
BB<-data.table(model=c("A. As reported, index 1.52","A2. Diameters converted to 1.52","A2 with no attenuation below 0.30 µm","A2 with all diameters × 1.32","A2 with humidity-dependent growth","Fine volume below 0.5 µm"),
  R2=c(r2(EF$A_S5,yf),r2(EF$A2_S5,yf),AT[sizes=="FIDAS converted to 1.52"]$R2_a0,ct(1.32),r2(EF$W_S5,yf),r2(EF$A2_V,yf)),set="All 815 days")
B2<-data.table(model=c("B. Daily index from composition","C. B with water uptake","D. C with black carbon absorption"),R2=c(r2(E$B_S5,log(dm$pa)),r2(E$C_S5,log(dm$pa)),r2(E$D_S5,log(dm$pa))),set="471 days with composition")
BB<-rbind(BB,B2); print(BB[,.(model,R2=round(R2,3),set)]); fwrite(BB,"manchester_figure5_model_values.csv")
print(RD[,.(median_ratio=round(median(N_030_040),2)),by=.(period=perf(day))])
# Shows: figure5_composition_and_instruments.png: A, points over time, daily FIDAS/SMPS number ratio for 0.20-0.30, 0.30-0.40 and 0.40-0.56 um on a log axis, with documented dates as vertical lines. B, dot plot of R2 for nine predictors of PurpleAir, 0.77 to 0.98.
# Methods:
# 1. Hours with 45 or more valid FIDAS minutes and 9 or more SMPS scans; days with 12 or more such hours.
# 2. Particle number in each size range was summed for each instrument and the daily FIDAS/SMPS ratio taken.
# 3. Vertical lines mark dates read from the Manchester processing scripts and the ACSM report.
# 4. Panel B: R2 for daily ln(PurpleAir) in calendar months left out, with humidity and temperature in every model.
# 5. Models use the Figure 5 response; converted diameters assume white light collected near 90 degrees.
L<-melt(RD[,.(day,`0.20 to 0.30 µm`=N_020_030,`0.30 to 0.40 µm`=N_030_040,`0.40 to 0.56 µm`=N_040_056)],id.vars="day")
evd<-data.table(day=as.IDate(c("2020-05-26","2021-02-10","2021-06-24","2021-08-23","2021-09-16","2021-10-27","2021-11-10","2021-12-09")),lab=c("SMPS latex check","CPC comparison starts","SMPS latex checks","ACSM filament change","CPC comparison","CPC switch","SMPS interrupted","SMPS resumes"))
pA<-ggplot(L,aes(day,value,colour=variable,shape=variable))+geom_hline(yintercept=1,colour="grey60",linewidth=.3)+geom_vline(data=evd,aes(xintercept=day),colour="grey35",linewidth=.3,linetype="22")+geom_point(size=.5,alpha=.6)+
  geom_text(data=evd,aes(x=day,y=9,label=lab),inherit.aes=FALSE,angle=90,hjust=1,vjust=-.35,size=2.3,colour="grey25")+scale_y_log10(breaks=c(.1,.2,.5,1,2,5),limits=c(.08,9.5))+scale_colour_manual(values=c("#0072B2","#D55E00","#009E73"))+scale_shape_manual(values=c(16,17,15))+
  scale_x_date(date_breaks="6 months",date_labels="%b %Y")+labs(x=NULL,y="FIDAS / SMPS particle number",colour=NULL,shape=NULL,title="The two instruments drift apart in steps of particle number")+guides(colour=guide_legend(override.aes=list(size=2,alpha=1)))+
  theme_classic(base_size=9)+theme(legend.position="bottom",plot.title=element_text(size=9),axis.text=element_text(size=7),legend.text=element_text(size=8))
BB[,model:=factor(model,levels=rev(model))]
pB<-ggplot(BB,aes(R2,model,shape=set))+geom_vline(xintercept=seq(.75,1,.05),colour="grey90",linewidth=.3)+geom_point(size=2.2,colour="#0072B2")+geom_text(aes(label=sprintf("%.2f",R2)),hjust=-.4,size=2.5)+scale_shape_manual(values=c(16,17))+scale_x_continuous(limits=c(.75,1.02),breaks=seq(.75,1,.05))+
  labs(x="R² for daily ln(PurpleAir), months left out",y=NULL,shape=NULL,title="Any upward shift in diameter lifts the model about as much as water uptake")+theme_classic(base_size=9)+theme(legend.position="bottom",plot.title=element_text(size=9),axis.text.y=element_text(size=8),axis.text.x=element_text(size=7),legend.text=element_text(size=8))
tg<-theme(plot.tag=element_text(face="bold",size=10)); g<-(pA+tg)/(pB+tg)+plot_layout(heights=c(1.25,1))+plot_annotation(tag_levels="a")
ggsave("figure5_composition_and_instruments.png",g,width=7.2,height=7,dpi=300); graphics.off()

# ---- part 9
# Shows: figure5_composition_and_instruments.png: A, points over time, daily FIDAS/SMPS number ratio for 0.20-0.30, 0.30-0.40 and 0.40-0.56 um on a log axis, with eight documented dates as numbered vertical lines. B, dot plot of R2 for nine predictors of PurpleAir, 0.77 to 0.98.
# Changed: date labels replaced by numbers 1 to 8 above the lines; the key to the numbers goes in the caption.
# Methods:
# 1. Hours with 45 or more valid FIDAS minutes and 9 or more SMPS scans; days with 12 or more such hours.
# 2. Particle number in each size range was summed for each instrument and the daily FIDAS/SMPS ratio taken.
# 3. Vertical lines mark dates read from the Manchester processing scripts and the ACSM report.
# 4. Panel B: R2 for daily ln(PurpleAir) in calendar months left out, with humidity and temperature in every model.
# 5. Models use the Figure 5 response; converted diameters assume white light collected near 90 degrees.
evd[,`:=`(num=as.character(1:8),xl=day+c(0,0,0,-12,10,-8,6,22))]
pA<-ggplot(L,aes(day,value,colour=variable,shape=variable))+geom_hline(yintercept=1,colour="grey60",linewidth=.3)+geom_segment(data=evd,aes(x=day,xend=day,y=.08,yend=7),inherit.aes=FALSE,colour="grey35",linewidth=.3,linetype="22")+geom_point(size=.5,alpha=.6)+
  geom_text(data=evd,aes(x=xl,y=9,label=num),inherit.aes=FALSE,size=2.6,colour="black")+scale_y_log10(breaks=c(.1,.2,.5,1,2,5),limits=c(.08,10))+scale_colour_manual(values=c("#0072B2","#D55E00","#009E73"))+scale_shape_manual(values=c(16,17,15))+
  scale_x_date(date_breaks="6 months",date_labels="%b %Y")+labs(x=NULL,y="FIDAS / SMPS particle number",colour=NULL,shape=NULL,title="The two instruments drift apart in steps of particle number")+guides(colour=guide_legend(override.aes=list(size=2,alpha=1)))+
  theme_classic(base_size=9)+theme(legend.position="bottom",plot.title=element_text(size=9),axis.text=element_text(size=7),legend.text=element_text(size=8))
tg<-theme(plot.tag=element_text(face="bold",size=10)); g<-(pA+tg)/(pB+tg)+plot_layout(heights=c(1.25,1))+plot_annotation(tag_levels="a")
ggsave("figure5_composition_and_instruments.png",g,width=7.2,height=7,dpi=300); graphics.off(); print(evd[,.(num,day,lab)])

