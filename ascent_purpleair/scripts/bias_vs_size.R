source(if(file.exists("sensor_key.R")) "sensor_key.R" else "../sensor_key.R") # sensor("M001") gives the sensor number of a code; the numbers are not published
# bias_vs_size.R
# How much of PurpleAir's PM2.5 bias does particle size explain at ASCENT stations? Same method as the JPL analysis.
# Run: Rscript bias_vs_size.R      Input: output/merged_hourly.parquet (made by build_merged_hourly.R)
#
# Choices fixed before any model was fitted
#   - PurpleAir PM2.5 = mean of the CF=1 channels. RSIG hourly files hold only hours with >= 23 readings (75%).
#   - An hour is dropped only if channels differ by > 5 ug/m3 AND > 61% (JPL rule).
#   - Sensor health: a sensor failing that rule in > 10% of its hours is not used as a main sensor.
#   - Size: ASCENT qc 1, and months flagged implausible (smps_month_plausible) left out.
#   - RH = EPA RH at the station (PurpleAir's own RH is missing for a quarter of Look Rock hours); PurpleAir RH as sensitivity.
#   - Days are local standard days with >= 18 complete hours. Daily is the main result.
#   - SMPS sees up to ~0.81 um (common top bin), so every size measure is "sub-0.81 um". Diameters are mobility diameters.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
OUT <- "./ascent_purpleair"; O <- function(f) file.path(OUT,"output",f)
source(file.path(OUT,"scripts/size_helpers.R")); set.seed(1); options(width=220)
MAIN <- c("Rubidoux","LookRock","SouthDeKalb"); EXTRA <- c("QueensCollege","Lawrenceville"); SITES <- c(MAIN,EXTRA)
PRIMARY <- c(Rubidoux=sensor("M119"),LookRock=sensor("M168"),SouthDeKalb=sensor("M145"),QueensCollege=sensor("M004"),Lawrenceville=sensor("M179"))
REFTYPE <- c(Rubidoux="BAM",LookRock="TEOM",SouthDeKalb="T640X, optical",QueensCollege="T640, optical",Lawrenceville="T640X, optical")
SIZE <- c(smd="Sauter diameter, 0.1-0.81 um",smd25="Sauter diameter, 0.25-0.81 um",mmd="Mass median diameter, <0.81 um",
          pred="Predicted response",pred_limit="Predicted response, detection limit")
MIN_HOURS_DAY <- 18; DENS <- c(1.3,1.5,1.7)

m <- as.data.table(arrow::read_parquet(O("merged_hourly.parquet")))
m[,`:=`(pa=(pa_cf1_a+pa_cf1_b)/2,ref=ref_pm25,rh=epa_rh,smd=size_smd_010_081,smd25=size_smd_025_081,mmd=size_mmd_lt081,pred=size_pred,
  pred_limit=size_pred_limit,pabs=size_pred_abs,pabs_limit=size_pred_abs_limit,V=size_vol_lt081,day=as.integer(local_std_day))]
m[,week:=floor((day+3)/7)]
m[site=="QueensCollege",rh:=pa_rh]   # no EPA RH near Queens College for these hours: the PurpleAir's own RH is used there
sm <- m$acsm_organics_STP_ug_m3+m$acsm_sulfate_STP_ug_m3+m$acsm_nitrate_STP_ug_m3+m$acsm_ammonium_STP_ug_m3
gd <- m$acsm_qc==1 & sm>0.2; gd[is.na(gd)] <- FALSE                      # fractions are meaningless at ~0 mass
m[,`:=`(org=fifelse(gd,acsm_organics_STP_ug_m3,NA_real_),so4=fifelse(gd,acsm_sulfate_STP_ug_m3,NA_real_),no3=fifelse(gd,acsm_nitrate_STP_ug_m3,NA_real_),nr=fifelse(gd,sm,NA_real_))]
m[,`:=`(f_org=org/nr,f_so4=so4/nr,f_no3=no3/nr)]

## Filters, with counts at each step
steps <- function(d) list(`sensor hours`=rep(TRUE,nrow(d)),`>= 23 readings`=d$pa_n_readings>=23,`both channels`=!is.na(d$pa),`pass A/B rule`=!d$pa_ab_fail,
  `size qc 1`=d$smps_qc==1&is.finite(d$smd)&is.finite(d$smd25),`size month plausible`=d$smps_month_plausible,`reference PM2.5`=!is.na(d$ref),`RH`=!is.na(d$rh))
prep <- function(st) { d <- m[station==st]; k <- rep(TRUE,nrow(d)); n <- integer(0); for(s in names(S<-steps(d))) { k <- k & S[[s]]%in%TRUE; n[s] <- sum(k) }
  h <- d[k]; list(h=h,n=n) }
to_daily <- function(h) { v <- c("pa","ref","rh","pa_rh",names(SIZE),"pabs","pabs_limit","V")
  d <- h[,c(list(hours=.N,hours_comp=sum(!is.na(nr)),org=mean(org,na.rm=TRUE),so4=mean(so4,na.rm=TRUE),no3=mean(no3,na.rm=TRUE),nr=mean(nr,na.rm=TRUE)),lapply(.SD,mean,na.rm=FALSE)),by=.(day,week),.SDcols=v][hours>=MIN_HOURS_DAY]
  d[hours_comp<MIN_HOURS_DAY,c("org","so4","no3","nr"):=NA]; d[,`:=`(f_org=org/nr,f_so4=so4/nr,f_no3=no3/nr)][] }
bias <- function(d) { d <- d[ref>0]; d[,`:=`(ratio=pa/ref,diff=pa-ref)]; for(q in DENS) d[,(paste0("unmeas",q)):=1-q*V/ref]; d[] }
P <- lapply(PRIMARY,prep); H <- lapply(P,function(x) bias(copy(x$h))); D <- lapply(P,function(x) bias(to_daily(x$h)))
cnt <- rbindlist(lapply(SITES,function(s) data.table(site=s,sensor=PRIMARY[[s]],step=c(names(P[[s]]$n),"hourly, reference >= 1","hourly, reference >= 5",">= 18 h days","  of which with ACSM"),
  n=c(P[[s]]$n,H[[s]][ref>=1,.N],H[[s]][ref>=5,.N],nrow(D[[s]]),D[[s]][!is.na(f_org),.N])))); fwrite(cnt,O("bias_filter_counts.csv"))
cat("\n== Sample sizes\n"); print(dcast(cnt,factor(step,unique(step))~factor(site,SITES),value.var="n"))

SITES <- SITES[vapply(D[SITES],nrow,1L)>0]; cat("stations with days:",SITES,"\n")   # a station without complete size distributions has none
SETS <- list(`Daily`=D,`Hourly, ref >= 1`=lapply(H,function(d) d[ref>=1]),`Hourly, ref >= 5`=lapply(H,function(d) d[ref>=5]))

## Range check
pc <- function(x) sprintf("%.3g / %.3g / %.3g",quantile(x,.05,na.rm=T),median(x,na.rm=T),quantile(x,.95,na.rm=T))
rng <- rbindlist(lapply(c("Daily","Hourly, ref >= 1"),function(t) rbindlist(lapply(SITES,function(s) SETS[[t]][[s]][,data.table(set=t,site=s,n=.N,ref=pc(ref),pa=pc(pa),ratio=pc(ratio),smd=pc(smd),smd25=pc(smd25),mmd=pc(mmd),pred=pc(pred),pred_limit=pc(pred_limit),unmeas1.5=pc(unmeas1.5),rh=pc(rh))]))))
fwrite(rng,O("bias_ranges.csv")); cat("\n== 5th / 50th / 95th percentiles\n"); print(rng)

## R2 of nested models with whole-week bootstrap, computed from per-week cross-products
gram <- function(d,y,xs) { d <- d[complete.cases(d[,c(y,xs),with=FALSE])]; Z <- cbind(1,as.matrix(d[,xs,with=FALSE]),d[[y]])
  Z[,-1] <- scale(Z[,-1]); w <- split(seq_len(nrow(Z)),d$week); list(n=nrow(Z),G=vapply(w,function(i) crossprod(Z[i,,drop=FALSE]),matrix(0,ncol(Z),ncol(Z))),p=ncol(Z)) }
r2g <- function(G,ix) { p <- nrow(G); y <- p; X <- G[ix,ix]; b <- tryCatch(solve(X,G[ix,y]),error=function(e) NULL); if(is.null(b)) return(NA_real_); 1-(G[y,y]-sum(b*G[ix,y]))/(G[y,y]-G[1,y]^2/G[1,1]) }
nested <- function(d,y,base,add,B=N_BOOT) { g <- gram(d,y,c(base,add)); nb <- length(base); i0 <- seq_len(1+nb); i1 <- seq_len(1+nb+length(add)); K <- dim(g$G)[3]
  one <- function(k) { G <- rowSums(g$G[,,k,drop=FALSE],dims=2); c(if(nb) r2g(G,i0) else 0,r2g(G,i1)) }
  e <- one(seq_len(K)); b <- replicate(B,one(sample(K,replace=TRUE))); q <- function(x) quantile(x,c(.025,.975),na.rm=TRUE,names=FALSE)
  G <- rowSums(g$G,dims=2); sgn <- if(length(add)==1) sign(solve(G[i1,i1],G[i1,g$p])[max(i1)]) else NA_real_
  data.table(n=g$n,weeks=K,R2_base=e[1],R2_full=e[2],gain=e[2]-e[1],gain_lo=q(b[2,]-b[1,])[1],gain_hi=q(b[2,]-b[1,])[2],sign_adj=sgn) }
main <- rbindlist(lapply(names(SETS),function(t) rbindlist(lapply(SITES,function(s) rbindlist(lapply(names(SIZE),function(x) rbindlist(lapply(c("ratio","diff"),function(y) {
  d <- SETS[[t]][[s]]; a <- r2_ci(d,y,x); cbind(data.table(set=t,site=s,reference=REFTYPE[[s]],measure=SIZE[[x]],var=x,bias=y),a,nested(d,y,c("rh","ref"),x)[,.(R2_rh_ref=R2_base,R2_plus_size=R2_full,gain,gain_lo,gain_hi,sign_adj)]) }))))))))
fwrite(main,O("bias_r2_by_size.csv"))
rnd <- function(d,k=2) d[,lapply(.SD,function(v) if(is.numeric(v)) round(v,k) else v)]
cat("\n== Size against bias, daily\n"); print(rnd(main[set=="Daily",!c("set","var","reference")]),nrows=60)
cat("\n== Size against bias, hourly (ratio only)\n"); print(rnd(main[set!="Daily"&bias=="ratio",!c("var","reference","bias")]),nrows=60)

## Predicted absolute signal against PurpleAir PM2.5 (no division by the reference anywhere)
AX <- c(pabs="Predicted signal",pabs_limit="Predicted signal, detection limit",V="SMPS volume",ref="Reference PM2.5")
ab <- rbindlist(lapply(c("Daily","Hourly, ref >= 1"),function(t) rbindlist(lapply(SITES,function(s) rbindlist(lapply(names(AX),function(x) cbind(data.table(set=t,site=s,predictor=AX[[x]]),r2_ci(SETS[[t]][[s]],"pa",x))))))))
fwrite(ab,O("bias_absolute_signal.csv")); cat("\n== R2 for PurpleAir PM2.5 itself\n"); print(rnd(ab),nrows=60)

## Unmeasured share: reference is in both axes, so compare with what chance alone gives
unm <- rbindlist(lapply(SITES,function(s) rbindlist(lapply(DENS,function(q) { d <- D[[s]]; obs <- cor(d$ratio,1-q*d$V/d$ref)^2
  g <- cut(d$ref,unique(quantile(d$ref,0:5/5)),include.lowest=TRUE)
  n1 <- replicate(N_BOOT,cor(d$ratio,1-q*sample(d$V)/d$ref)^2)                                     # volume shuffled over all days
  n2 <- replicate(N_BOOT,{v <- ave(d$V,g,FUN=function(z) z[sample.int(length(z))]); cor(d$ratio,1-q*v/d$ref)^2})   # shuffled only among days with similar reference PM2.5
  data.table(site=s,density=q,n=nrow(d),median_share=median(1-q*d$V/d$ref),negative_days=mean(q*d$V/d$ref>1),slope_sign=sign(cor(d$ratio,1-q*d$V/d$ref)),R2=obs,null_all_median=median(n1),null_all_95=quantile(n1,.95),null_similarPM_median=median(n2),null_similarPM_95=quantile(n2,.95),p_similarPM=mean(n2>=obs)) }))))
fwrite(unm,O("bias_unmeasured_share.csv")); cat("\n== Unmeasured share (daily) and its built-in correlation\n"); print(rnd(unm))

## Composition: identical rows for all four models. Cross-validation leaves out one week at a time
cvr <- function(d,y,xs) { p <- numeric(nrow(d)); for(w in unique(d$week)) { i <- d$week==w; p[i] <- predict(lm(reformulate(xs,y),d[!i]),d[i]) }; sqrt(mean((d[[y]]-p)^2)) }
CF <- c("f_org","f_so4","f_no3")
comp <- rbindlist(lapply(c("Daily","Hourly, ref >= 1"),function(t) rbindlist(lapply(SITES,function(s) { d <- SETS[[t]][[s]][!is.na(f_org)&!is.na(rh)]; if(nrow(d)<30) return(data.table(set=t,site=s,bias=NA_character_,n=nrow(d)))
  rbindlist(lapply(c("ratio","diff"),function(y) { b <- c("rh","ref"); M <- list(base=b,size=c(b,"smd"),comp=c(b,CF),both=c(b,"smd",CF)); r <- sapply(M,function(x) r2(d,y,x)); a <- sapply(M,function(x) summary(lm(reformulate(x,y),d))$adj.r.squared); cv <- sapply(M,function(x) cvr(d,y,x))
    g1 <- nested(d,y,b,CF); g2 <- nested(d,y,c(b,"smd"),CF); g3 <- nested(d,y,c(b,CF),"smd")
    data.table(set=t,site=s,bias=y,n=nrow(d),weeks=uniqueN(d$week),R2_base=r[1],R2_size=r[2],R2_comp=r[3],R2_both=r[4],adj_base=a[1],adj_size=a[2],adj_comp=a[3],adj_both=a[4],cv_base=cv[1],cv_size=cv[2],cv_comp=cv[3],cv_both=cv[4],
      comp_after_size=g2$gain,comp_after_size_lo=g2$gain_lo,comp_after_size_hi=g2$gain_hi,size_after_comp=g3$gain,size_after_comp_lo=g3$gain_lo,size_after_comp_hi=g3$gain_hi) })) }),fill=TRUE)),fill=TRUE)
fwrite(comp,O("bias_composition.csv")); cat("\n== Composition (Sauter 0.1-0.81 um; cv = leave-one-week-out RMSE)\n"); print(rnd(comp),nrows=40)

## Transfer between the main sites (daily)
tr <- rbindlist(lapply(MAIN,function(f) rbindlist(lapply(setdiff(MAIN,f),function(g) rbindlist(lapply(c("ratio","diff"),function(y) { a <- D[[f]][!is.na(rh)]; b <- D[[g]][!is.na(rh)]
  M <- c(list(`RH + PM2.5`=c("rh","ref"),`mean only`=character(0)),setNames(lapply(names(SIZE),function(x) c("rh","ref",x)),paste("RH + PM2.5 +",SIZE)))
  rbindlist(lapply(names(M),function(k) { ft <- lm(reformulate(if(length(M[[k]])) M[[k]] else "1",y),a); data.table(fit=f,test=g,bias=y,model=k,n_fit=nrow(a),n_test=nrow(b),RMSE=sqrt(mean((b[[y]]-predict(ft,b))^2)),mean_error=mean(predict(ft,b)-b[[y]])) })) }))))))
tr[,vs_no_size:=RMSE/RMSE[model=="RH + PM2.5"]-1,by=.(fit,test,bias)]; fwrite(tr,O("bias_transfer.csv"))
cat("\n== Transfer, ratio: RMSE\n"); print(rnd(dcast(tr[bias=="ratio"],factor(model,unique(model))~fit+test,value.var="RMSE"),3)); cat("\n== Transfer, difference (ug/m3): RMSE\n"); print(rnd(dcast(tr[bias=="diff"],factor(model,unique(model))~fit+test,value.var="RMSE")))

## Sensitivity: other sensors within 100 m of the main sites, and PurpleAir RH in place of EPA RH
ot <- unique(m[site%in%MAIN&pa_dist_m<=100,.(site,station,pa_dist_m=pa_dist_m[1]),by=.(st2=station)][,.(site,station,pa_dist_m)])
sens <- rbindlist(lapply(seq_len(nrow(ot)),function(i) { st <- ot$station[i]; x <- m[station==st]; f <- mean(x$pa_ab_fail,na.rm=TRUE); d <- bias(to_daily(prep(st)$h)); r <- data.table(site=ot$site[i],station=st,ab_fail=f,healthy=f<=.10,days=nrow(d))
  if(nrow(d)<30) return(r); u <- r2_ci(d,"ratio","smd",300); u2 <- r2_ci(d,"ratio","pred",300); g <- nested(d,"ratio",c("rh","ref"),"smd",300)
  cbind(r,data.table(ratio=median(d$ratio),R2_smd=u$R2,lo=u$lo,hi=u$hi,sign=u$slope_sign,R2_pred=u2$R2,R2_rh_ref=g$R2_base,gain_smd=g$gain,gain_lo=g$gain_lo,gain_hi=g$gain_hi)) }),fill=TRUE)[order(site,-healthy)]
fwrite(sens,O("bias_other_sensors.csv")); cat("\n== Other sensors within 100 m (daily, ratio)\n"); print(rnd(sens),nrows=40)
prh <- rbindlist(lapply(MAIN,function(s) { d <- D[[s]][!is.na(pa_rh)]; cbind(site=s,nested(d,"ratio",c("pa_rh","ref"),"smd"),EPA_RH_same_days=nested(d,"ratio",c("rh","ref"),"smd",10)$gain) })); cat("\n== PurpleAir RH instead of EPA RH (daily ratio, Sauter)\n"); print(rnd(prh))

## Original PMS5003 against the newer version at Rubidoux (332 m from the station), same hours
VS <- setNames(rep(c("original","newer"),each=3),c(sensor("M074"),sensor("M040"),sensor("M165"),sensor("M112"),sensor("M144"),sensor("M107")))
v <- m[station%in%names(VS)&!is.na(pa)&!is.na(ref)&ref>=5]; cat("\n== Rubidoux version test: channel level, reference >= 5\n")
print(v[,.(version=VS[station[1]],pms=pa_pms_first[1],n=.N,ab_fail=round(mean(pa_ab_fail),3),A_over_ref=round(median(pa_cf1_a/ref),2),B_over_ref=round(median(pa_cf1_b/ref),2),rA=round(cor(pa_cf1_a,ref,method="spearman"),2),rB=round(cor(pa_cf1_b,ref,method="spearman"),2)),by=station])
ver <- rbindlist(lapply(list(c(sensor("M040"),sensor("M165"),sensor("M112")),c(sensor("M040"),sensor("M165"),sensor("M112"),sensor("M107"))),function(u) { a <- m[station%in%u&smps_qc==1&smps_month_plausible%in%TRUE&pa_ab_fail==FALSE&!is.na(ref)&!is.na(rh)&is.finite(smd)]; hh <- a[,.N,by=hour][N==length(u),hour]; a <- a[hour%in%hh]
  rbindlist(lapply(u,function(z) { d <- bias(a[station==z]); d <- d[ref>=1]; dd <- bias(to_daily(a[station==z])); r <- r2_ci(d,"ratio","smd",300); r2d <- if(nrow(dd)>=30) r2_ci(dd,"ratio","smd",300) else NULL
    data.table(sensors_compared=length(u),station=z,version=VS[[z]],hours=nrow(d),ratio=median(d$ratio),R2_smd_h=r$R2,lo=r$lo,hi=r$hi,sign=r$slope_sign,R2_pred_h=r2_ci(d,"ratio","pred",10)$R2,days=nrow(dd),R2_smd_d=if(is.null(r2d)) NA_real_ else r2d$R2) })) }))
fwrite(ver,O("bias_pms_version.csv")); print(rnd(ver))

## Added AFTER seeing the figure: a group of Rubidoux days near 350 nm with ratios near 1. Shown as a check only; the main results keep them
rb <- D$Rubidoux[,.(date=as.Date(day,origin="1970-01-01"),week,ratio,ref,pa,rh,smd,pred,pred_limit,mass_over_ref=1.5*V/ref,V)]
cat("\n== Rubidoux days with Sauter > 325 nm\n"); print(rnd(rb[smd>325])); cat("by month:\n"); print(rnd(rb[,.(days=.N,smd=median(smd),ratio=median(ratio),mass_over_ref=median(mass_over_ref)),by=.(month=format(date,"%Y-%m"))]))
ju <- D$Rubidoux[format(as.Date(day,origin="1970-01-01"),"%Y-%m")%in%c("2024-07","2024-08")==FALSE]
jul <- rbindlist(lapply(names(SIZE),function(x) cbind(measure=SIZE[[x]],r2_ci(ju,"ratio",x),nested(ju,"ratio",c("rh","ref"),x)[,.(R2_base,gain,gain_lo,gain_hi)]))); cat("without July-August 2024:\n"); print(rnd(jul)); fwrite(jul,O("bias_rubidoux_without_jul_aug.csv"))

## Figure
theme_set(theme_classic(base_size=9)+theme(axis.text=element_text(size=7.5,colour="black"),plot.title=element_text(size=9),plot.tag=element_text(face="bold",size=11),legend.title=element_blank(),legend.position="bottom"))
COL <- c(Rubidoux="#1F6FA8",LookRock="#C4622D",SouthDeKalb="#4B4B4B",QueensCollege="#8A6FB0",Lawrenceville="#3E8E5A"); NM <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",QueensCollege="Queens College",Lawrenceville="Lawrenceville")
NL <- setNames(sprintf("%s (%d d)",NM,sapply(names(NM),function(s) nrow(D[[s]]))),names(NM))
pD <- rbindlist(lapply(MAIN,function(s) D[[s]][,.(site=s,smd,ratio)])); yl <- c(0,max(3,ceiling(quantile(pD$ratio,.995)*2)/2)); off <- pD[ratio>yl[2],.N]; cat("\nPoints above the plotted range:",off,"of",nrow(pD),"\n")
pan <- function(s) { a <- main[set=="Daily"&site==s&var=="smd"&bias=="ratio"]
  ggplot(pD[site==s],aes(smd,ratio))+geom_hline(yintercept=1,linetype="dashed",colour="#6B6B6B",linewidth=.4)+geom_point(size=.8,alpha=.45,colour=COL[[s]])+geom_smooth(method="lm",formula=y~x,se=FALSE,colour="black",linewidth=.6)+
    coord_cartesian(xlim=range(pD$smd),ylim=yl)+labs(title=sprintf("%s (%s)\n%d days, R\u00b2 = %.2f (%.2f\u2013%.2f)",NM[[s]],REFTYPE[[s]],a$n,a$R2,a$lo,a$hi),x="Sauter diameter, 0.1\u20130.81 \u00b5m (nm)",y=expression("PurpleAir / reference " * PM[2.5])) }
SH <- c(smd="Sauter,\n0.1\u20130.81 \u00b5m",smd25="Sauter,\n0.25\u20130.81 \u00b5m",mmd="Mass median\ndiameter",pred="Predicted\nresponse",pred_limit="Predicted,\ndetection limit")
fd <- main[set=="Daily"&bias=="ratio"]; fd[,`:=`(name=factor(SH[var],rev(SH)),Site=factor(NL[site],NL))]
dot <- function(x,lo,hi,ti,xl) ggplot(fd,aes(.data[[x]],name,colour=Site,shape=Site))+geom_pointrange(aes(xmin=.data[[lo]],xmax=.data[[hi]]),position=position_dodge(width=-.75),size=.3,linewidth=.5)+scale_colour_manual(values=setNames(COL,NL))+scale_shape_manual(values=setNames(c(16,17,15,1,2),NL))+
  scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.25))+labs(title=ti,x=xl,y=NULL)+theme(panel.grid.major.x=element_line(colour="#E5E5E5",linewidth=.3))
fig <- (pan("Rubidoux")+pan("LookRock")+pan("SouthDeKalb"))/((dot("R2","lo","hi","Size alone, daily ratio",expression(R^2*" (95% interval)"))+dot("gain","gain_lo","gain_hi","Added to RH + PM2.5",expression("Gain in "*R^2*" (95% interval)")))+plot_layout(guides="collect"))+plot_layout(heights=c(1,1.25))+plot_annotation(tag_levels="a",theme=theme(legend.position="bottom"))
ggsave(O("bias_vs_size.png"),fig,width=7.6,height=6.8,dpi=300,bg="white"); cat("Resamples without an R2, left out in all:",R2_LEFT_OUT$n,"of",R2_LEFT_OUT$of,"\n"); cat("Done\n")
