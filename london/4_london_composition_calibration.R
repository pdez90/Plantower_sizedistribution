# Step 4. Four models (M1-M4) in London, and calibration carried between Manchester and London.
# Uses objects from step 3: A, HL, XL, DL, U, SHIFT, MA, S1, XM, DM, qsca, TF, LO, HI, show.
# Extra input: MANCHESTER/manchester_composition_daily.csv
NB<-2000
resp<-function(time,X,D){k<-D>=LO&D<=HI; X<-X[,k,drop=FALSE]; D<-D[k]; v<-as.vector(X%*%(pi/6*D^3)); o<-data.table(time=time); for(n in names(TF)) set(o,j=paste0("R_",n),value=as.vector(X%*%(pi/4*D^2*qsca(D)*TF[[n]](D)))/v); o}
RN<-paste0("R_",names(TF))
base_days<-function(air,R){h<-air[,.(time,pa=pa_med,ref,rh=rh/100,temp)]; h<-merge(h[complete.cases(h)],R,by="time",all.x=TRUE); h[,day:=as.IDate(time)]
  d<-h[,c(.(nh=.N,ns=sum(!is.na(R_fig5)),pa=mean(pa),ref=mean(ref),rh=mean(rh),temp=mean(temp)),lapply(.SD,mean,na.rm=TRUE)),by=day,.SDcols=RN]; d[nh>=18&ns>=18&pa>=1&ref>=1]}
fold<-function(d){d<-d[org+so4+no3>.2]; d[,`:=`(sulf=so4/(org+so4+no3),nitr=no3/(org+so4+no3),mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2,lpa=log(pa),lref=log(ref),B=log(pa/ref))]; setorder(d,day); d[]}
# London composition: hourly, "<x" set to frac*x, "<0" to 0, blanks missing
lon_comp<-function(frac=.5,orgx=1){num<-function(v){v<-trimws(as.character(v)); b<-startsWith(v,"<")&!is.na(v); n<-suppressWarnings(as.numeric(sub("^<","",v))); fifelse(b,frac*n,n)}
  h<-data.table(time=U$end+SHIFT*3600,org=pmax(num(U$org),0)*orgx,so4=pmax(num(U$so4),0),no3=pmax(num(U$no3),0),nh4=pmax(num(U$nh4),0)); h[,day:=as.IDate(time)]
  h[!is.na(org)&!is.na(so4)&!is.na(no3),.(nc=.N,org=mean(org),so4=mean(so4),no3=mean(no3),nh4=if(sum(!is.na(nh4))>=18) mean(nh4,na.rm=TRUE) else NA_real_),by=day][nc>=18]}
RL<-base_days(A,resp(HL$time,XL,DL)); LD<-function(...) fold(merge(RL,lon_comp(...),by="day")); L4<-LD()
MC<-fread(file.path(MANCHESTER,"manchester_composition_daily.csv")); MC[,day:=as.IDate(date)]; for(v in c("Org","SO4","NO3","NH4")) set(MC,j=v,value=pmax(MC[[v]],0))
MC<-MC[n_acsm_h>=18&!is.na(Org)&!is.na(SO4)&!is.na(NO3),.(day,org=Org,so4=SO4,no3=NO3,nh4=NH4)]
M4d<-fold(merge(base_days(MA[,.(time,pa_med,ref,rh,temp)],resp(S1$time,XM,DM)),MC,by="day"))
cat("\n== 7. Composition and calibration\nLondon days",nrow(L4),"in",uniqueN(L4$mon),"months; Manchester days",nrow(M4d),"in",uniqueN(M4d$mon),"months,",format(min(M4d$day)),"to",format(max(M4d$day)),"\n")
desc<-function(d,s) d[,.(site=s,days=.N,pa=median(pa),ref=median(ref),ratio=median(pa/ref),rh=median(rh),temp=median(temp),sulf=median(sulf),nitr=median(nitr),R_fig5=median(R_fig5),acsm_over_ref=median((org+so4+no3+nh4)/ref,na.rm=TRUE),r_acsm_ref=cor(org+so4+no3,ref))]
DE<-rbind(desc(L4,"London"),desc(M4d,"Manchester")); show(DE); fwrite(DE,"london_composition_site_summary.csv")
SETS<-function(R) list(M1=NULL,M2="lR",M3=c("sulf","nitr"),M4=c("lR","sulf","nitr")); ME<-c("rh","rh2","temp")
XX<-function(d,xs) as.matrix(cbind(1,d[,..xs])); ols<-function(X,y){b<-qr.coef(qr(X),y); b[is.na(b)]<-0; b}
lomoP<-function(d,y,xs){X<-XX(d,xs); p<-numeric(nrow(d)); for(m in unique(d$mon)){i<-d$mon==m; p[i]<-X[i,,drop=FALSE]%*%ols(X[!i,,drop=FALSE],y[!i])}; p}
draws<-function(d,seed) {set.seed(seed); g<-split(seq_len(nrow(d)),d$wk); lapply(1:NB,function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE))}
q95<-function(x) unname(quantile(x,c(.025,.975)))
# predictions with months left out, refitted in every resample of weeks: one column per resample. Works from cross-products by month and week, so it is fast;
# checked below against lomoP on the resampled rows.
counts<-function(w,n) vapply(w,tabulate,numeric(n),nbins=n)
refitP<-function(X,y,mon,wk,cn){m<-colMeans(X); s<-apply(X,2,sd); m[1]<-0; s[1]<-1; Z<-sweep(sweep(X,2,m),2,s,"/"); p<-ncol(Z); cell<-paste(mon,wk); u<-unique(cell); f<-match(cell,u); cm<-mon[match(u,cell)]; one<-match(u,cell); ms<-unique(mon)
  XX2<-rowsum(Z[,rep(1:p,p)]*Z[,rep(1:p,each=p)],f); Xy<-rowsum(Z*y,f); vapply(seq_len(ncol(cn)),function(b){k<-cn[one,b]; A<-colSums(XX2*k); v<-colSums(Xy*k); o<-rep(NA_real_,length(y))
    for(h in ms){j<-cm==h; if(!any(k[j]>0)) next; cf<-tryCatch(solve(matrix(A-colSums(XX2[j,,drop=FALSE]*k[j]),p),v-colSums(Xy[j,,drop=FALSE]*k[j])),error=function(e) rep(NA_real_,p)); r<-mon==h; o[r]<-Z[r,,drop=FALSE]%*%cf}; o},numeric(length(y)))}
wmean<-function(v,cn){v[cn==0]<-0; colSums(v*cn)/colSums(cn)}          # mean over the resampled rows, one value per resample
{d<-copy(L4)[1:nrow(L4)]; w<-draws(d,1)[1:3]; X<-XX(d,c("lpa",ME,"sulf","nitr")); q<-refitP(X,d$lref,d$mon,d$wk,counts(w,nrow(d))); for(b in 1:3) stopifnot(max(abs(q[w[[b]],b]-lomoP(d[w[[b]]],d$lref[w[[b]]],c("lpa",ME,"sulf","nitr"))))<1e-6)}
# Intervals: _lo and _hi refit the models in every resample, as for ASCENT; _lo_fixed and _hi_fixed keep the predictions fixed.
within4<-function(d,case,Rv="R_fig5",tg="ref"){d<-copy(d); set(d,j="lR",value=log(d[[Rv]])); y<-log(d[[tg]]); t0<-d[[tg]]; B<-d$lpa-y; set(d,j="ly",value=y); w<-draws(d,1); cn<-counts(w,nrow(d))
  C<-sapply(SETS(),function(s) lomoP(d,y,c("lpa",ME,s))); E<-sapply(SETS(),function(s) lomoP(d,B,c("ly",ME,s))); ae<-abs(exp(C)-t0); se<-(E-B)^2; st<-(B-mean(B))^2
  bm<-t(vapply(w,function(i) colMeans(ae[i,])-mean(ae[i,1]),numeric(4))); br<-t(vapply(w,function(i) -(colSums(se[i,])-sum(se[i,1]))/sum((B[i]-mean(B[i]))^2),numeric(4)))
  vb<-wmean(matrix(B^2,length(B),NB),cn)-wmean(matrix(B,length(B),NB),cn)^2
  rm4<-sapply(SETS(),function(s) wmean(abs(exp(refitP(XX(d,c("lpa",ME,s)),y,d$mon,d$wk,cn))-t0),cn)); rr<-sapply(SETS(),function(s) 1-wmean((refitP(XX(d,c("ly",ME,s)),B,d$mon,d$wk,cn)-B)^2,cn)/vb); rm4<-rm4-rm4[,1]; rr<-rr-rr[,1]; stopifnot(mean(is.na(rm4))<.01,mean(is.na(rr))<.01); qn<-function(x) unname(quantile(x,c(.025,.975),na.rm=TRUE))
  data.table(case=case,model=colnames(C),days=nrow(d),R2_bias=1-colSums(se)/sum(st),dR2=-(colSums(se)-sum(se[,1]))/sum(st),dR2_lo=apply(rr,2,qn)[1,],dR2_hi=apply(rr,2,qn)[2,],MAE=colMeans(ae),dMAE=colMeans(ae)-mean(ae[,1]),dMAE_lo=apply(rm4,2,qn)[1,],dMAE_hi=apply(rm4,2,qn)[2,],
    mean_error=colMeans(exp(C)-t0),R2_ln_pm=1-colSums((C-y)^2)/sum((y-mean(y))^2),dR2_lo_fixed=apply(br,2,q95)[1,],dR2_hi_fixed=apply(br,2,q95)[2,],dMAE_lo_fixed=apply(bm,2,q95)[1,],dMAE_hi_fixed=apply(bm,2,q95)[2,])}
W4<-list(within4(L4,"London, main"),within4(M4d,"Manchester, same terms"),within4(L4,"London, no attenuation below 0.30 um","R_fig5_noatt"),within4(L4,"London, Equation 16","R_eq16"),
  within4(LD(orgx=1.6),"London, organics x 1.6"),within4(LD(frac=0),"London, below detection = 0"),within4(LD(frac=1),"London, below detection = limit"),
  within4(L4[year(day)==2020],"London, 2020"),within4(L4[year(day)>=2021],"London, 2021-22"))
La<-L4[!is.na(nh4)][,acsm:=org+so4+no3+nh4][acsm>=1]; W4<-c(W4,list(within4(La,"London, ACSM mass as target",tg="acsm"),within4(La,"London, same days, FIDAS as target")))
W4<-rbindlist(W4); cat("\nwithin site, months left out\n"); show(W4); fwrite(W4,"london_composition_models.csv")
cat("\ncoefficients, all days, bias model M4 and M3 (ln PurpleAir/reference); shares per 0.1\n"); CO<-rbindlist(lapply(list(London=L4,Manchester=M4d),function(d){d<-copy(d)[,lR:=log(R_fig5)]; f3<-coef(lm(B~lref+rh+rh2+temp+sulf+nitr,d)); f4<-coef(lm(B~lref+rh+rh2+temp+lR+sulf+nitr,d)); f2<-coef(lm(B~lref+rh+rh2+temp+lR,d)); data.table(M3_sulf=f3["sulf"]/10,M3_nitr=f3["nitr"]/10,M4_sulf=f4["sulf"]/10,M4_nitr=f4["nitr"]/10,M2_lnR=f2["lR"],M4_lnR=f4["lR"],cor_lnR_sulf=cor(d$lR,d$sulf),cor_lnR_nitr=cor(d$lR,d$nitr))}),idcol="site"); show(CO); fwrite(CO,"london_composition_coefficients.csv")
# transfer
transfer<-function(tr,te,case,Rv="R_fig5"){tr<-copy(tr); te<-copy(te); set(tr,j="lR",value=log(tr[[Rv]])); set(te,j="lR",value=log(te[[Rv]])); S<-lapply(SETS(),function(s) c("lpa",ME,s)); Xa<-lapply(S,XX,d=tr); Xb<-lapply(S,XX,d=te)
  pr<-function(i,j) sapply(names(S),function(m) Xb[[m]][j,,drop=FALSE]%*%ols(Xa[[m]][i,,drop=FALSE],tr$lref[i])); P<-pr(seq_len(nrow(tr)),seq_len(nrow(te))); loc<-lomoP(te,te$lref,S$M1)
  off<-function(P,y) sweep(P,2,colMeans(P-y)); ae<-abs(exp(P)-te$ref); ao<-abs(exp(off(P,te$lref))-te$ref); wa<-draws(tr,1); wb<-draws(te,2)
  bt<-vapply(seq_len(NB),function(b){j<-wb[[b]]; p<-pr(wa[[b]],j); r<-te$ref[j]; m<-colMeans(abs(exp(p)-r)); o<-colMeans(abs(exp(off(p,te$lref[j]))-r)); c(m-m[1],o-o[1])},numeric(8))
  data.table(case=case,model=names(S),train_days=nrow(tr),test_days=nrow(te),MAE=colMeans(ae),dMAE=colMeans(ae)-mean(ae[,1]),lo=apply(bt[1:4,],1,q95)[1,],hi=apply(bt[1:4,],1,q95)[2,],mean_error=colMeans(exp(P)-te$ref),R2_ln_pm=1-colSums((P-te$lref)^2)/sum((te$lref-mean(te$lref))^2),
    MAE_offset_removed=colMeans(ao),dMAE_off=colMeans(ao)-mean(ao[,1]),off_lo=apply(bt[5:8,],1,q95)[1,],off_hi=apply(bt[5:8,],1,q95)[2,],MAE_local_M1=mean(abs(exp(loc)-te$ref)),MAE_uncorrected=mean(abs(te$pa-te$ref)))}
pr3<-function(x) fifelse(x<=as.IDate("2020-08-31"),"to Aug 2020",fifelse(x<as.IDate("2021-08-24"),"Sep 2020 to 23 Aug 2021","from 24 Aug 2021"))
T4<-list(transfer(M4d,L4,"Manchester to London"),transfer(L4,M4d,"London to Manchester"))
for(v in c("R_fig5_noatt","R_eq16")) T4<-c(T4,list(transfer(M4d,L4,paste("Manchester to London,",v),v),transfer(L4,M4d,paste("London to Manchester,",v),v)))
for(p in unique(pr3(M4d$day))) T4<-c(T4,list(transfer(M4d[pr3(day)==p],L4,paste("Manchester",p,"to London")),transfer(L4,M4d[pr3(day)==p],paste("London to Manchester",p))))
T4<-c(T4,list(transfer(M4d,LD(orgx=1.6),"Manchester to London, London organics x 1.6"))); T4<-rbindlist(T4); cat("\ntransfer between sites\n"); show(T4); fwrite(T4,"london_transfer.csv")
fwrite(L4,"london_composition_daily.csv")
