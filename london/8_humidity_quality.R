# Step 8. Calibration error with original, checked and independent weather on the same days, beside the gain from size and composition (M4 minus M1).
# London: 1 median of three PurpleAirs, 2 PA5, 3 AQMesh AQM389 at the same site. Manchester: 1 all PurpleAirs, 2 without PA3, 3 the station's outdoor sensor.
# Uses objects from steps 3 and 4: A, MA, W, L4, M4d, lomoP, draws, q95, XX, ols, SETS, ME, show. Writes humidity_quality.csv, humidity_two_by_two.csv and humidity_quality_later_fault.csv
esw<-function(t) 6.112*exp(17.62*t/(243.12+t)); housing<-function(rh,t) pmin(rh*esw(t)/esw(t+2.7),100)      # same water vapour, air 2.7 C warmer (Malings et al. 2020)
daily8<-function(h,base){h<-h[!is.na(pa)&!is.na(ref)&!is.na(r2)&!is.na(t2)]; h[,`:=`(r4=housing(r3,t3),day=as.IDate(time))]
  d<-h[,.(n1=sum(!is.na(r1)&!is.na(t1)),n3=sum(!is.na(r3)&!is.na(t3)),rh1=mean(r1,na.rm=TRUE)/100,rh2_=mean(r2)/100,rh3=mean(r3,na.rm=TRUE)/100,rh4=mean(r4,na.rm=TRUE)/100,t1=mean(t1,na.rm=TRUE),t2=mean(t2),t3=mean(t3,na.rm=TRUE)),by=day]
  d<-merge(copy(base)[,lR:=log(R_fig5)],d[n1>=18&n3>=18],by="day"); stopifnot(max(abs(d$rh-d$rh2_))<1e-9); setorder(d,day); d[]}
W8<-fread("manchester_pa_weather.csv"); W8[,time:=as.POSIXct(time,tz="UTC")]
DL8<-daily8(A[,.(time,pa=pa_med,ref,r1=rh_median3,t1=temp_median3,r2=rh,t2=temp,r3=indep_rh,t3=indep_temp)],L4)
DM8<-daily8(merge(MA[,.(time,pa=pa_med,ref,r2=rh,t2=temp,r3=orh,t3=otemp)],W8[,.(time,r1=rh_all,t1=temp_all)],by="time"),M4d)
epa8<-function(pa,rh) .524*pa-8.62*rh+5.75
wset<-function(d,k){z<-copy(d); z[,`:=`(rh=get(c("rh1","rh2_","rh3")[k]),temp=get(c("t1","t2","t3")[k]))]; z[,rh2:=rh^2]; z}
preds8<-function(d){P<-list(EPA_original=epa8(d$pa,d$rh1),EPA_checked=epa8(d$pa,d$rh2_),EPA_independent=epa8(d$pa,d$rh3),EPA_independent_housing=epa8(d$pa,d$rh4))
  for(k in 1:3){z<-wset(d,k); s<-c("original","checked","independent")[k]; for(m in c("M1","M2","M3","M4")) P[[paste0(m,"_",s)]]<-exp(lomoP(z,z$lref,c("lpa",ME,SETS()[[m]])))}; as.matrix(as.data.table(P))}
cmp8<-list(c("EPA_checked","EPA_original"),c("EPA_independent","EPA_original"),c("EPA_independent_housing","EPA_original"),c("EPA_independent_housing","EPA_checked"),c("M1_checked","M1_original"),c("M1_independent","M1_original"),c("M1_independent","M1_checked"),
  c("M4_checked","M1_checked"),c("M4_original","M1_original"),c("M4_independent","M1_independent"),c("M1_checked","EPA_checked"))
# Intervals: _lo and _hi refit the local models in every resample of weeks; _fixed keeps the predictions. The EPA correction has fixed coefficients, so both are the same for it.
# Weeks are resampled over the whole record; a sub-period (keep) is scored on its own days in each resample.
refit8<-function(d,seed=1){cn<-counts(draws(d,seed),nrow(d)); P<-list(); for(k in 1:3){z<-wset(d,k); for(m in c("M1","M4")) P[[paste0(m,"_",c("original","checked","independent")[k])]]<-exp(refitP(XX(z,c("lpa",ME,SETS()[[m]])),z$lref,z$mon,z$wk,cn))}
  for(n in c("EPA_original","EPA_checked","EPA_independent","EPA_independent_housing")) P[[n]]<-matrix(preds8(d)[,n],nrow(d),NB); list(cn=cn,E=lapply(P,function(p) abs(p-d$ref)))}
qn8<-function(x) unname(quantile(x,c(.025,.975),na.rm=TRUE)); mb8<-function(R,n,keep) wmean(R$E[[n]][keep,],R$cn[keep,])
hq<-function(d,site,P,R,keep=rep(TRUE,nrow(d))){e<-d[keep]; P<-P[keep,]; ae<-abs(P-e$ref); w<-draws(e,1)
  rbindlist(lapply(cmp8,function(v){x<-ae[,v[1]]-ae[,v[2]]; ci<-q95(vapply(w,function(i) mean(x[i]),0)); cr<-qn8(mb8(R,v[1],keep)-mb8(R,v[2],keep)); data.table(site=site,days=nrow(e),with=v[1],against=v[2],MAE_with=mean(ae[,v[1]]),MAE_against=mean(ae[,v[2]]),change=mean(x),lo=cr[1],hi=cr[2],lo_fixed=ci[1],hi_fixed=ci[2],mean_error_with=mean(P[,v[1]]-e$ref),mean_error_against=mean(P[,v[2]]-e$ref))}))}
PL8<-preds8(DL8); RL8<-refit8(DL8); RM8<-refit8(DM8); late<-DL8$day>=as.IDate("2021-06-01"); H8<-rbind(hq(DL8,"London",PL8,RL8),hq(DL8,"London, June to December 2021",PL8,RL8,late),hq(DM8,"Manchester",preds8(DM8),RM8))
cat("\n== 12. Humidity quality\nLondon days",nrow(DL8),"of",nrow(L4),"; Manchester days",nrow(DM8),"of",nrow(M4d),"\nmedian humidity (original, checked, independent, independent in housing)\n")
for(z in list(DL8,DL8[late],DM8)) cat(round(100*sapply(z[,.(rh1,rh2_,rh3,rh4)],median),1),"\n"); show(H8); fwrite(H8,"humidity_quality.csv")
# two by two for the local calibration: A M1 original weather, B M1 checked, C M4 original, D M4 checked
two8<-function(d,site,P,R,keep=rep(TRUE,nrow(d))){br<-sapply(c("M1_original","M1_checked","M4_original","M4_checked"),function(n) mb8(R,n,keep)); d<-d[keep]; ae<-abs(P[keep,c("M1_original","M1_checked","M4_original","M4_checked")]-d$ref); f<-function(m) unname(c(m,m[2]-m[1],m[3]-m[1],m[4]-m[2],m[4]-m[3],(m[4]-m[2])-(m[3]-m[1]),m[3]-m[2]))
  v<-f(colMeans(ae)); ci<-apply(vapply(draws(d,1),function(i) f(colMeans(ae[i,])),numeric(10)),1,q95); cr<-apply(apply(br,1,f),1,qn8)
  data.table(site=site,days=nrow(d),quantity=c("A: M1, original","B: M1, checked","C: M4, original","D: M4, checked","B-A","C-A","D-B","D-C","(D-B)-(C-A)","C-B"),MAE=v,lo=cr[1,],hi=cr[2,],lo_fixed=ci[1,],hi_fixed=ci[2,])}
T8<-rbind(two8(DL8,"London",PL8,RL8),two8(DL8,"London, June to December 2021",PL8,RL8,late),two8(DM8,"Manchester",preds8(DM8),RM8)); cat("\ntwo by two, local calibration\n"); show(T8); fwrite(T8,"humidity_two_by_two.csv")
# fault after calibration: M1 and M4 fitted on London days before June 2021 with sound weather, applied from June 2021 with either weather
tr<-wset(DL8,2)[!late]; te<-lapply(1:3,function(k) wset(DL8,k)[late]); fitp<-function(i,m,z){xs<-c("lpa",ME,SETS()[[m]]); as.vector(exp(XX(z,xs)%*%ols(XX(tr,xs)[i,,drop=FALSE],tr$lref[i])))}
ref8<-te[[1]]$ref; wa<-draws(tr,1); wb<-draws(te[[1]],2); all8<-seq_len(nrow(tr))
f8<-function(i,j){m<-function(p) mean(abs(p-ref8)[j]); a<-m(fitp(i,"M1",te[[1]])); b<-m(fitp(i,"M1",te[[2]])); e<-m(fitp(i,"M4",te[[2]])); c(M1_failed=a,M1_sound=b,M4_sound=e,failed_minus_sound=a-b,M4_minus_M1=e-b)}
v8<-f8(all8,seq_along(ref8)); b8<-vapply(seq_len(NB),function(b) f8(wa[[b]],wb[[b]]),numeric(5)); ci<-apply(b8,1,q95)
F8<-data.table(quantity=names(v8),train_days=nrow(tr),test_days=length(ref8),value=v8,lo=ci[1,],hi=ci[2,]); cat("\nfitted before June 2021, applied June to December 2021\n"); show(F8); fwrite(F8,"humidity_quality_later_fault.csv")
