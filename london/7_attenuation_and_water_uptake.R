# Step 7. Attenuation below 0.30 um and water uptake at the laser, two by two, in London.
#   A: Figure 5 attenuation, no growth    B: no attenuation, no growth    C: attenuation, growth at laser RH    D: no attenuation, growth at laser RH
# Laser RH: dew point unchanged, air 4.8 C (or 3.2 C) warmer than outdoors (Ouimette 2026, Sensors 26, 7353). Outdoor temperature = PurpleAir housing temperature - 2.7 C (Malings et al. 2020).
# Uses objects from steps 3 and 4: A, HL, XL, DL, qsca, TF, LO, HI, MET, lomo, r2, lon_comp, draws, q95, show. Writes london_attenuation_and_water_uptake.csv
# Two 95% intervals for every difference, from the same 2,000 resamples of weeks. *_refit_lo and *_refit_hi: the four models fitted again in every resample; the paper uses these.
#   *_fixed_lo and *_fixed_hi: predictions of the excluded months kept fixed; narrower, for comparison. See ../R/refitted_rmse.R.
source("../R/refitted_rmse.R")
HOUSING<-2.7
es<-function(t) 6.112*exp(17.62*t/(243.12+t))                                   # Magnus, hPa
rh_laser<-function(rh,th,dT) pmin(rh*es(th)/es(th-HOUSING+dT),100)              # rh and th as measured in the housing; dT = laser minus outdoors
g3<-function(rh,k){aw<-pmin(rh/100,.95); (1+k*aw/(1-aw))^(1/3)}                 # diameter growth from dry
# hygroscopicity from ACSM composition, with the densities and kappas used for Manchester (chloride and black carbon are not in the UK-AIR tables)
dens<-c(org=1.4,as=1.77,an=1.72); kap<-c(org=.15,as=.5,an=.6)
kappa_of<-function(C){v<-cbind(C$org/dens["org"],C$so4*132.14/96.06/dens["as"],C$no3*80.04/62/dens["an"]); as.vector(v%*%kap/rowSums(v))}
CP<-lon_comp()[org+so4+no3>.2]; CP<-CP[day%in%L$day]; KL<-median(kappa_of(CP)); CS<-copy(CP)[day>=as.IDate("2021-03-01"),so4:=so4/.62]; KS<-median(kappa_of(CS))
cat("\n== 11. Attenuation and water uptake\ncomposition days",nrow(CP),"; kappa median",round(KL,3),"(5th to 95th percentile",paste(round(quantile(kappa_of(CP),c(.05,.95)),3),collapse=" to "),"); with sulfate scaled",round(KS,3),"\n")
# hourly base: the hours and days of the main London test
h7<-merge(A[,.(time,pa=pa_med,ref,rh,temp)],data.table(time=HL$time,row=seq_len(nrow(HL))),by="time"); h7<-h7[complete.cases(h7)]; h7[,day:=as.IDate(time)]; h7<-h7[day%in%L$day]
kb<-DL>=LO&DL<=HI; X7<-XL[h7$row,kb,drop=FALSE]; D7<-DL[kb]; mdry<-complex(real=1.52,imaginary=.002)
# signals after growth from the measured size: g = growth relative to the measured size, gd = growth relative to dry (sets the index)
grown<-function(rh=NULL,k=KL,sample=0){n<-nrow(h7); if(is.null(rh)){g<-gd<-rep(1,n)} else {gd<-round(g3(rh,k),2); g<-round(gd/g3(sample,k),3)}
  o<-matrix(0,n,2,dimnames=list(NULL,c("att","none"))); key<-paste(g,gd); for(u in unique(key)){j<-which(key==u); w<-1/gd[j[1]]^3; Dw<-D7*g[j[1]]; q<-qsca(Dw,mdry*w+1.33*(1-w))*pi/4*Dw^2
    o[j,1]<-X7[j,,drop=FALSE]%*%(q*TF$fig5(Dw)); o[j,2]<-X7[j,,drop=FALSE]%*%(q*TF$fig5_noatt(Dw))}
  list(S=o,g=g,rh=rh)}
dry<-grown()
two<-function(case,gr,keep=function(d) rep(TRUE,length(d)),k=KL){d<-cbind(h7[,.(day,pa,rh,temp)],A=dry$S[,1],B=dry$S[,2],C=gr$S[,1],D=gr$S[,2]); d<-d[,lapply(.SD,mean),by=day]; d<-d[keep(day)]
  d[,`:=`(rh2=rh^2,mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)))]; setorder(d,day); y<-log(d$pa); M<-c("A","B","C","D")
  E<-sapply(M,function(m){z<-copy(d); set(z,j="q",value=log(d[[m]])); lomo(z,y,c("q",MET))}); f<-function(r){r<-unname(r); c(BA=r[2]-r[1],CA=r[3]-r[1],DB=r[4]-r[2],DC=r[4]-r[3],inter=(r[4]-r[3])-(r[2]-r[1]),CB=r[3]-r[2])}
  R7<-refitted_rmse(cbind(1,as.matrix(d[,..MET])),log(as.matrix(d[,..M])),y,d$mon,d$wk,week_draws(d$wk,NB,1)); stopifnot(abs(R7$est-sqrt(colMeans(E^2)))<1e-9); e<-f(R7$est); ci<-lapply(R7[c("refit","fixed")],function(b) apply(apply(b,1,f),1,q95r)); hh<-keep(h7$day)
  o<-data.table(case=case,days=nrow(d),months=uniqueN(d$mon),kappa=k,median_growth=median(gr$g[hh]),growth_p95=unname(quantile(gr$g[hh],.95)),median_rh=median(gr$rh[hh]))
  for(m in M) set(o,j=paste0("R2_",m),value=r2(E[,m],y)); for(m in M) set(o,j=paste0("RMSE_",m),value=sqrt(mean(E[,m]^2)))
  for(n in names(e)) {set(o,j=n,value=e[[n]]); for(w in names(ci)) {set(o,j=paste0(n,"_",w,"_lo"),value=ci[[w]][1,n]); set(o,j=paste0(n,"_",w,"_hi"),value=ci[[w]][2,n])}}; set(o,j="resamples_not_fitted",value=R7$failed); o}
r48<-rh_laser(h7$rh,h7$temp,4.8); r32<-rh_laser(h7$rh,h7$temp,3.2); r0<-rh_laser(h7$rh,h7$temp,0); main<-grown(r48)
W7<-list(two("Main: laser 4.8 C warmer",main),two("Laser 3.2 C warmer",grown(r32)),two("Growth at outdoor RH",grown(r0)),two("kappa 0.267 (Manchester)",grown(r48,.267),k=.267),two("kappa, sulfate scaled",grown(r48,KS),k=KS))
for(s in c(30,40,50)) W7<-c(W7,list(two(paste0("SMPS sample at ",s,"% RH"),grown(r48,sample=s))))
for(yy in list(2020,2021:2022)) W7<-c(W7,list(two(paste("Main,",paste(range(yy),collapse="-")),main,function(d) year(d)%in%yy)))
W7<-rbindlist(W7); cat("housing RH median",round(median(h7$rh),1),"; outdoor",round(median(r0),1),"; laser +4.8 C",round(median(r48),1),"; laser +3.2 C",round(median(r32),1),"\n")
stopifnot(nrow(L)==W7$days[1],abs(W7$R2_A[1]-R[case=="London"&predictor==lab["fig5"]]$R2)<1e-9,abs(W7$R2_B[1]-R[case=="London"&predictor==lab["fig5_noatt"]]$R2)<1e-9)   # A and B must equal step 3
options(width=220); show(W7); fwrite(W7,"london_attenuation_and_water_uptake.csv")
