# composition_data.R   Shared by composition_transfer.R and the scripts that rebuild its daily data: hourly data after quality control (m), daily(), the calibration models and their scores.
# daily(): min_hours = complete hours a day needs; min_pm = lowest daily PurpleAir and reference PM2.5 kept, ug/m3.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
set.seed(1); options(width=200)
ROOT <- "."; HERE <- file.path(ROOT,"aim1_composition"); O <- function(f) file.path(HERE,"output",f)
SITES <- c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville"); NB <- 2000
mn <- function(x) if(all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)

m <- as.data.table(arrow::read_parquet(file.path(ROOT,"ascent_purpleair/output/merged_hourly.parquet")))[site%in%SITES]
m[,pa:=(pa_cf1_a+pa_cf1_b)/2]
health <- m[pa_n_readings>=23&!is.na(pa),.(hours=.N,fail=mean(pa_ab_fail%in%TRUE)),by=.(site,station,pa_ascent_named)]
cat("\n== Sensors left out for channel disagreement\n"); print(health[fail>.10])
m <- m[pa_n_readings>=23&!is.na(pa)&!(pa_ab_fail%in%TRUE)][health[fail<=.10,.(site,station)],on=.(site,station),nomatch=0]

## Composition, hourly. BC: qc 1, or qc 3 only because of flag 644A. Metals: qc 1.
num <- function(n) if(n%in%names(m)) m[[n]] else rep(NA_real_,nrow(m))
el <- function(e) { v <- num(paste0("xact_",e,"_STP_ng_m3")); q <- num(paste0("xact_",e,"_qc")); fifelse(q%in%1,v,NA_real_)/1000 }
g <- m$acsm_qc%in%1
m[,`:=`(org=fifelse(g,acsm_organics_STP_ug_m3,NA_real_),so4=fifelse(g,acsm_sulfate_STP_ug_m3,NA_real_),no3=fifelse(g,acsm_nitrate_STP_ug_m3,NA_real_))]
m[,bc:=fifelse(bc_qc%in%1|(bc_qc%in%3&bc_flag%in%"644A"),bc6_STP_ng_m3/1000,NA_real_)]
for(e in c("Al","Si","Ca","Fe","Ti")) set(m,j=paste0("el_",e),value=el(e))
cat("\n== Share of hours with each crustal element (qc 1)\n"); print(m[,lapply(.SD,function(x) round(mean(!is.na(x)),2)),by=site,.SDcols=patterns("^el_")])
cat("\n== Median crustal elements, ug/m3\n"); print(m[,lapply(.SD,function(x) signif(median(x,na.rm=TRUE),2)),by=site,.SDcols=patterns("^el_")])
# Dust from Ca, Fe and Ti only (as oxides, with the IMPROVE factors). Al and Si are missing at some sites and are not made up for, so this is less than all dust, so that the definition is the same at every site
m[,dust:=(1.63*el_Ca+2.42*el_Fe+1.94*el_Ti)]

daily <- function(d,rh,tc,min_hours=18,min_pm=1) {   # one value per site-hour first, then days
  h <- d[,.(pa=median(pa),n=.N,rh=median(get(rh),na.rm=TRUE),tc=median(get(tc),na.rm=TRUE),ref=ref_pm25[1],org=org[1],so4=so4[1],no3=no3[1],bc=bc[1],dust=dust[1]),by=.(site,hour,day=as.integer(local_std_day))]
  h <- h[!is.na(pa)&!is.na(ref)&is.finite(rh)&is.finite(tc)]
  D <- h[,.(hours=.N,hc=sum(!is.na(org)&!is.na(so4)&!is.na(no3)),hb=sum(!is.na(bc)),hd=sum(!is.na(dust)),pa=mean(pa),ref=mean(ref),rh=mean(rh)/100,tc=mean(tc),org=mn(org),so4=mn(so4),no3=mn(no3),bc=mn(bc),dust=mn(dust)),by=.(site,day)]
  shares(D[hours>=min_hours&hc>=min_hours&(if(min_pm>0) pa>=min_pm&ref>=min_pm else pa>0&ref>0)]) }
shares <- function(D) { for(v in c("org","so4","no3","bc","dust")) set(D,j=v,value=pmax(D[[v]],0))
  D[,nr:=org+so4+no3]; D <- D[nr>.2]; D[,`:=`(s_so4=so4/nr,s_no3=no3/nr,tot=nr+bc+dust)][,`:=`(s_bc=bc/tot,s_dust=dust/tot)]
  if("hb"%in%names(D)) D[hb<12|hd<12,`:=`(s_bc=NA_real_,s_dust=NA_real_)]
  D[,`:=`(lp=log(pa),ly=log(ref),week=floor((day+3)/7))][] }
F <- list(`PurpleAir only`="lp",`+ humidity, temp.`="lp+rh+I(rh^2)+tc",`+ core composition`="lp+rh+I(rh^2)+tc+s_so4+s_no3",`+ full composition`="lp+rh+I(rh^2)+tc+s_so4+s_no3+s_bc+s_dust")
fitp <- function(f,tr,te) { tr <- copy(tr)[,w:=1/.N,by=site]; exp(predict(lm(as.formula(paste("ly~",f)),tr,weights=w),te)) }
loso <- function(D,sites=unique(D$site)) { P <- copy(D[site%in%sites]); for(k in names(F)) P[,(k):=NA_real_]
  for(s in sites) { i <- which(P$site==s); for(k in names(F)) set(P,i,k,fitp(F[[k]],P[site!=s],P[i])) }
  P[,`EPA correction`:=.524*pa-.0862*100*rh+5.75][,`Uncorrected`:=pa][] }
sc <- function(P,ks) rbindlist(lapply(ks,function(k) P[,.(model=k,n=.N,MAE=mean(abs(get(k)-ref)),bias=mean(get(k)-ref),RMSE=sqrt(mean((get(k)-ref)^2)),R2=cor(get(k),ref)^2),by=site]))
gain <- function(P,a,b,sites) { W <- P[,.(d=sum(abs(get(a)-ref)-abs(get(b)-ref)),n=.N),by=.(site,week)]
  bt <- sapply(sites,function(s) { w <- W[site==s]; replicate(NB,{i <- sample(nrow(w),replace=TRUE); sum(w$d[i])/sum(w$n[i])}) })
  e <- sapply(sites,function(s) W[site==s,sum(d)/sum(n)]); q <- function(x) quantile(x,c(.025,.975))
  rbind(data.table(site=sites,cut=e,lo=apply(bt,2,q)[1,],hi=apply(bt,2,q)[2,]),data.table(site="Mean of sites",cut=mean(e),lo=q(rowMeans(bt))[1],hi=q(rowMeans(bt))[2]))[,comparison:=paste(b,"vs",a)][] }
r2 <- function(d) d[,lapply(.SD,function(v) if(is.numeric(v)) round(v,2) else v)]
