# ---- part 1
source("manchester_shared_composition.R")   # set-up and model functions
mk<-function(file,norg=1.50){Cx<-fread(file); Cx[,day:=as.IDate(date)]; setnames(Cx,gsub("\\.","",names(Cx))); Cx<-merge(days,Cx,by="day",all.x=TRUE); k<-comp(Cx,norg); k[!is.na(n)]}
sets<-list(good_only=mk("manchester_composition_daily_goodonly.csv"),organics_1.45=mk("manchester_composition_daily.csv",1.45),organics_1.55=mk("manchester_composition_daily.csv",1.55))
HMm<-readRDS("intermediate/composition_hourly_signals_main.rds")
vars<-setdiff(names(HMm),c("time","day","nh","row","n","k","kappa","gf"))
dayagg<-function(Hc){d<-Hc[,lapply(.SD,mean),by=day,.SDcols=vars]; d[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2)]; setorder(d,day); d}
sc<-function(Hc,lab,keep=NULL){d<-dayagg(Hc); if(!is.null(keep)) d<-d[day%in%keep]; y<-log(d$pa); f<-function(v){x<-copy(d);x[,q:=log(get(v))];lomo(x,y,c("q",met))}
  E<-sapply(c("A2_S5","B_S5","C_S5","D_S5","B_S16","C_S16","D_S16","B_V"),f,simplify=FALSE); w<-wkdraw(d); bt<-vapply(w,function(i) rm(E$B_S5[i])-rm(E$A2_S5[i]),0)
  data.table(case=lab,days=nrow(d),A2=r2(E$A2_S5,y),B=r2(E$B_S5,y),C=r2(E$C_S5,y),D=r2(E$D_S5,y),B_eq16=r2(E$B_S16,y),C_eq16=r2(E$C_S16,y),D_eq16=r2(E$D_S16,y),fine_volume=r2(E$B_V,y),B_minus_A2_rmse=rm(E$B_S5)-rm(E$A2_S5),lo=quantile(bt,.025),hi=quantile(bt,.975))}
out<-list(sc(HMm,"Main (flag-2 low values kept, organics 1.50)"))
for(nm in names(sets)){t0<-Sys.time(); Hx<-run_models(sets[[nm]],nm); cat(nm,"days",uniqueN(Hx$day),format(Sys.time()-t0),"\n"); out[[nm]]<-sc(Hx,nm)
  if(nm=="good_only") out$main_same_days<-sc(HMm,"Main, on the good-only days",keep=unique(Hx$day))
  fwrite(rbindlist(out),"manchester_acsm_sensitivity.csv")}
res<-rbindlist(out); print(res[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)])
cat("good-only: median index",round(median(sets$good_only$n),3),"kappa",round(median(sets$good_only$kappa),3),"; organics 1.45 index",round(median(sets$organics_1.45$n),3),"; 1.55",round(median(sets$organics_1.55$n),3),"\n")

