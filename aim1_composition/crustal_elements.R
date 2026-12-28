# crustal_elements.R
# Can crustal elements from the ASCENT Xact flag times when much of the larger-particle mass (above 0.81 um) is missing from the SMPS?
# Run: Rscript crustal_elements.R 2>&1 | tee crustal_elements_log.txt     Writes output/el_* only; all inputs are read only.
#
# Choices fixed before any result was seen
#  - Elements: Al, Si, Ca, Ti, Fe. Controls that are not dust: Zn, black carbon. Quality flag 1 only.
#  - An element is usable at a site if its daily mean is above 3 times its daily uncertainty on at least 75% of days and fewer than 25% of its samples are exactly zero.
#    Daily uncertainty assumes independent errors between samples, which is generous to the instrument.
#  - Crustal mass from one element = concentration / its share of average upper crust (Taylor and McLennan 1985: Al 8.04, Si 30.8, Ca 3.00, Ti 0.30, Fe 3.50 % by mass).
#    Ca + Fe + Ti index = 1.63 Ca + 2.42 Fe + 1.94 Ti (IMPROVE factors), as in the earlier composition analysis.
#  - ASCENT has no measurement above 0.81 um. The stand-in is submicron SMPS volume lower than expected for the reference PM2.5 and humidity. It ranks days only.
#  - JPL is the direct test: GRIMM measures 0.25 to 2.5 um and the SPARTAN filters have the same elements by XRF.
#  - A flag means picking the quarter of days with the largest missing share. AUC 0.5 is chance.
source("./aim1_composition/calib_harness.R"); EL <- c("Al","Si","Ca","Ti","Fe"); CR <- c(Al=8.04,Si=30.8,Ca=3,Ti=.30,Fe=3.5)/100
auc <- function(x,y) { k <- is.finite(x)&!is.na(y); x <- x[k]; y <- y[k]; r <- rank(x); n1 <- sum(y); (sum(r[y])-n1*(n1+1)/2)/(n1*sum(!y)) }
bootw <- function(d,f,B=2000) { w <- split(seq_len(nrow(d)),d$week); simplify2array(mclapply(seq_len(B),function(b) f(d[unlist(w[sample(length(w),replace=TRUE)])]),mc.cores=NC)) }
sp <- function(x,y) suppressWarnings(cor(x,y,method="spearman",use="complete.obs"))

## ---- A. What was measured, and is it reliable? ----
x <- as.data.table(arrow::read_parquet(file.path(OUTA,"output/ascent_Xact_L2.parquet"),col_select=c("site","hour","sample_type","element","concentration_stp_ng_m3","uncertainty_stp_ng_m3","qc_outcome","sample_time_min")))[site%in%SITES&sample_type=="sample"]
off <- c(Rubidoux=-8,LookRock=-5,SouthDeKalb=-5,QueensCollege=-5,Lawrenceville=-5)
x <- unique(x[order(site,hour,element,qc_outcome)],by=c("site","hour","element"))[,`:=`(v=as.numeric(concentration_stp_ng_m3),u=as.numeric(uncertainty_stp_ng_m3),day=as.integer(as.Date(hour+3600*off[site],tz="UTC")))]
cat("\n== Elements reported, five sites\n",sort(unique(x$element)),"\n"); cat("Sample length, minutes\n"); print(x[element=="Ca",.N,by=.(site,sample_time_min)])
g <- x[qc_outcome==1&element%in%c(EL,"Zn","K","Mn")&is.finite(v)]; dy <- g[,.(n=.N,cov=sum(sample_time_min)/60,v=mean(v),u=sqrt(sum(u^2))/.N),by=.(site,element,day)][cov>=12]
A <- merge(g[,.(samples=.N,zero=mean(v<=0),above3=mean(v>3*u&v>0),median_ng=median(v),median_unc=median(u)),by=.(site,element)],dy[,.(days=.N,days_above3=mean(v>3*u&v>0),day_median_ng=median(v),day_p90_ng=quantile(v,.9)),by=.(site,element)],by=c("site","element"))
A[,usable:=zero<.25&days_above3>=.75]; print(A[order(match(element,c(EL,"K","Mn","Zn")),site)][,lapply(.SD,function(z) if(is.numeric(z)) signif(z,3) else z)],nrows=60); fwrite(A,O("el_A_reliability.csv"))
W <- dcast(dy,site+day~element,value.var="v")
cat("\n== Daily correlation (Spearman) of the elements that should move together, and with zinc\n"); print(W[,.(Ca_Ti=sp(Ca,Ti),Ca_Fe=sp(Ca,Fe),Fe_Ti=sp(Fe,Ti),Si_Ca=sp(Si,Ca),Si_Ti=sp(Si,Ti),Al_Si=sp(Al,Si),Fe_Zn=sp(Fe,Zn),Ca_Zn=sp(Ca,Zn),Ti_Zn=sp(Ti,Zn)),by=site][,lapply(.SD,function(z) if(is.numeric(z)) round(z,2) else z)])
cat("\n== Ratios of site means, beside average crust (Si/Ca 10.3, Al/Ca 2.7, Fe/Ca 1.17, Ti/Ca 0.10)\n"); print(W[,.(Si_Ca=mean(Si,na.rm=T)/mean(Ca,na.rm=T),Al_Ca=mean(Al,na.rm=T)/mean(Ca,na.rm=T),Fe_Ca=mean(Fe,na.rm=T)/mean(Ca,na.rm=T),Ti_Ca=mean(Ti,na.rm=T)/mean(Ca,na.rm=T)),by=site][,lapply(.SD,function(z) if(is.numeric(z)) round(z,2) else z)])
mo <- g[element%in%c("Ca","Ti","Fe","Si"),.(med=median(v),zero=mean(v<=0),unc=median(u)),by=.(site,element,mon=format(hour,"%Y-%m"))]; fwrite(mo,O("el_A_by_month.csv"))
cat("\n== Median hourly uncertainty by month, ng/m3 (jumps = instrument setting changed)\n"); print(dcast(mo[element%in%c("Ca","Ti")],mon~site+element,value.var="unc",fun.aggregate=function(z) signif(z[1],2)),nrows=30)

## ---- B. ASCENT: do crustal elements rise when the SMPS sees too little volume? ----
m0 <- unique(as.data.table(arrow::read_parquet(file.path(ROOT,"ascent_purpleair/output/merged_hourly.parquet"),col_select=c("site","hour","local_std_day","ref_pm25","epa_rh","smps_qc","smps_month_plausible","size_vol_lt081","bc_qc","bc_flag","bc6_STP_ng_m3")))[site%in%SITES],by=c("site","hour"))
m0 <- m0[!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC"))]
h <- m0[smps_qc==1&smps_month_plausible%in%TRUE&is.finite(size_vol_lt081)&is.finite(ref_pm25)&is.finite(epa_rh)][,BC:=fifelse(bc_qc%in%1|(bc_qc%in%3&bc_flag%in%"644A"),bc6_STP_ng_m3,NA_real_)]
Bd <- h[,.(hh=.N,V=mean(size_vol_lt081),ref=mean(ref_pm25),rh=mean(epa_rh)/100,BC=mn(BC)),by=.(site,day=as.integer(local_std_day))][hh>=18&ref>=1]; Bd <- merge(Bd,W,by=c("site","day"))[,`:=`(CFT=1.63*Ca+2.42*Fe+1.94*Ti,week=floor((day+3)/7),mon=format(as.Date(day,origin="1970-01-01"),"%Y-%m"))]
for(e in EL) Bd[,(paste0("dust_",e)):=100*get(e)/CR[[e]]/1000/ref]
cat("\n\n== Crustal mass as % of reference PM2.5, scaled from one element at a time (median, 90th percentile)\n"); du <- melt(Bd,id.vars="site",measure.vars=paste0("dust_",EL)); print(dcast(du[!is.na(value),.(c=sprintf("%.1f (%.1f)",median(value),quantile(value,.9))),by=.(site,variable)],site~variable,value.var="c")); fwrite(Bd,O("el_B_days.csv"))
PV <- c("Ca","Ti","Fe","Si","CFT","Zn","BC"); lg <- function(v) log(pmax(v,min(v[v>0],na.rm=TRUE)/2))
part <- function(d,month=FALSE) sapply(PV,function(p) { k <- d[is.finite(get(p))]; if(nrow(k)<40||k[,mean(get(p)<=0)]>.25) return(c(NA,NA)); y <- log(k$V); X <- lg(k[[p]]); f <- if(month&&uniqueN(k$mon)>1) ~log(ref)+rh+mon else ~log(ref)+rh; M <- model.matrix(f,k); ry <- -lm.fit(M,y)$residuals; rx <- lm.fit(M,X)$residuals; c(sp(rx,ry),auc(rx,ry>=quantile(ry,.75))) })
B1 <- rbindlist(lapply(intersect(SITES,Bd[,.N,by=site][N>=40,site]),function(s) rbindlist(lapply(c(FALSE,TRUE),function(mth) { d <- Bd[site==s]; e <- part(d,mth); b <- bootw(d,function(z) part(z,mth),1000); data.table(site=s,days=nrow(d),within_month=mth,element=PV,rho=e[1,],lo=apply(b[1,,],1,q95)[1,],hi=apply(b[1,,],1,q95)[2,],AUC=e[2,],AUC_lo=apply(b[2,,],1,q95)[1,],AUC_hi=apply(b[2,,],1,q95)[2,]) }))))
cat("\n== ASCENT: rank correlation of each element with the shortfall in submicron volume, given reference PM2.5 and humidity (positive = flags missing mass)\n"); print(dcast(B1[!is.na(rho)][,cell:=sprintf("%+.2f (%+.2f, %+.2f)",rho,lo,hi)],site+days+within_month~factor(element,PV),value.var="cell")); cat("\nAUC for the quarter of days with the largest shortfall\n"); print(dcast(B1[!is.na(rho)][,cell:=sprintf("%.2f (%.2f, %.2f)",AUC,AUC_lo,AUC_hi)],site+within_month~factor(element,PV),value.var="cell")); fwrite(B1[,cell:=NULL],O("el_B_ascent_flag.csv"))

## ---- C. JPL: the direct test ----
PRE <- file.path(HERE1,"output/jpl_prep"); xr <- fread(file.path(PRE,"filter_elements.csv")); jv <- fread(file.path(PRE,"filter_sizes.csv"))   # made by jpl_size_by_filter.R
cat("\n\n== JPL filters by XRF: share above the detection limit, median ng/m3\n"); print(xr[,.(n=.N,above_mdl=round(mean(v>mdl,na.rm=TRUE),2),median=round(median(v),1)),by=el])
jw <- dcast(unique(xr,by=c("start","el")),start~el,value.var="v"); j <- merge(jw,jv,by="start")[ref>=1]; j[,`:=`(CFT=1.63*Ca+2.42*Fe+1.94*Ti,Soil=2.2*Al+2.49*Si+1.63*Ca+2.42*Fe+1.94*Ti)]
cat("\nJPL filters with elements and GRIMM sizes:",nrow(j),"in",uniqueN(j$week),"weeks,",uniqueN(j$mon),"months\n"); j[,`:=`(soil_pct=100*Soil/1000/ref,miss_pct=100*share081)]
cat("Volume share above 0.81 um, %, and crustal mass as % of PM2.5 (quartiles)\n"); print(j[,.(q=c(.1,.25,.5,.75,.9),above081=round(quantile(miss_pct,c(.1,.25,.5,.75,.9)),1),soil=round(quantile(soil_pct,c(.1,.25,.5,.75,.9)),1),soil_as_pct_of_missing=round(quantile(100*soil_pct/miss_pct,c(.1,.25,.5,.75,.9))))])
PJ <- c("Al","Si","Ca","Ti","Fe","CFT","Soil","Zn","S"); lj <- function(v) log(pmax(v,min(v[v>0],na.rm=TRUE)/2))
pj <- function(d) sapply(PJ,function(p) { X <- lj(d[[p]]/1000/d$ref); Y <- d$share081; M <- cbind(1,log(d$g25),d$rh); k <- complete.cases(M,X,Y); rx <- lm.fit(M[k,],lj(d[[p]])[k])$residuals; ry <- lm.fit(M[k,],Y[k])$residuals; c(sp(X,Y),auc(X,Y>=quantile(Y,.75)),sp(rx,ry),auc(rx,ry>=quantile(ry,.75))) })
e <- pj(j); b <- bootw(j,pj); L <- apply(b,1:2,q95); f <- function(i) sprintf("%+.2f (%+.2f, %+.2f)",e[i,],L[1,i,],L[2,i,]); C1 <- data.table(element=PJ,share_rho=f(1),share_AUC=f(2),given_pm_rh_rho=f(3),given_pm_rh_AUC=f(4)); cat("\n== JPL: element share of PM2.5 against the measured volume share above 0.81 um; then the element given GRIMM PM2.5 and humidity\n"); print(C1)
fwrite(cbind(C1,setNames(as.data.table(t(e)),c("r1","a1","r2","a2"))),O("el_C_jpl_flag.csv")); fwrite(j,O("el_C_jpl_days.csv"))
ho <- function(d,form) { p <- rep(NA_real_,nrow(d)); for(u in unique(d$mon)) { i <- d$mon==u; p[i] <- predict(lm(form,d[!i]),d[i]) }; p }
d <- j[complete.cases(j[,.(share081,g25,rh,Ca,Ti,Fe,Si,Soil)])&is.finite(rh)]; d[,`:=`(lg=log(g25),lcft=lj(CFT/ref),lsoil=lj(Soil/ref),lca=lj(Ca/ref),lti=lj(Ti/ref),lCFT=lj(CFT),lSoil=lj(Soil))]
FM <- list(`training mean`=share081~1,`PM2.5 + humidity`=share081~lg+rh,`Ca+Fe+Ti share`=share081~lcft,`full soil share`=share081~lsoil,`Ca share`=share081~lca,`Ti share`=share081~lti,`PM2.5 + humidity + Ca+Fe+Ti`=share081~lg+rh+lCFT,`PM2.5 + humidity + full soil`=share081~lg+rh+lSoil)
P <- sapply(FM,function(z) ho(d,z)); E <- abs(P-d$share081)*100; wk <- split(seq_len(nrow(d)),d$week); bb <- simplify2array(mclapply(1:2000,function(b) colMeans(E[unlist(wk[sample(length(wk),replace=TRUE)]),]),mc.cores=NC))
C2 <- data.table(model=names(FM),MAE_pct_points=colMeans(E),R2=1-colSums((P-d$share081)^2)/sum((d$share081-mean(d$share081))^2),cut_vs_mean=colMeans(E)[1]-colMeans(E),lo=apply(bb[1,]-t(bb),2,q95)[1,],hi=apply(bb[1,]-t(bb),2,q95)[2,],cut_vs_pm=colMeans(E)[2]-colMeans(E),lo2=apply(bb[2,]-t(bb),2,q95)[1,],hi2=apply(bb[2,]-t(bb),2,q95)[2,]); cat("\n== JPL: predicting the missing share in months left out, percentage points;",nrow(d),"filters\n"); print(C2[,lapply(.SD,function(z) if(is.numeric(z)) round(z,2) else z)]); fwrite(C2,O("el_C_jpl_heldout.csv"))

## ---- D. Do crustal elements help explain or calibrate PurpleAir at ASCENT? ----
Dd <- merge(Z[site%in%S3],W[,.(site,day,Ca,Ti,Fe)],by=c("site","day"))[complete.cases(Ca,Ti,Fe)]; Dd[,`:=`(cft=1.63*Ca+2.42*Fe+1.94*Ti)][,`:=`(ldust=lg(cft/1000/nr),lCa=lg(Ca/1000/nr),lTi=lg(Ti/1000/nr))]
cat("\n\n== Days with elements, by site (all matched days:",nrow(Z[site%in%S3]),")\n"); print(Dd[,.(days=.N,weeks=uniqueN(week),months=uniqueN(mon)),by=site])
R <- score_sets(Dd,list(size="V3",dust="ldust",`size + dust`=c("V3","ldust"),Ca="lCa",Ti="lTi"),label="Crustal share of measured species"); show_sets(R); fwrite(R,O("el_D_purpleair.csv"))
cat("\nWithin-site slope of log(PurpleAir/reference) on log crustal share, given log(reference), RH, RH2, T, without and with size\n"); print(Dd[,{ a <- summary(lm(lr~ly+rh+I(rh^2)+tc+ldust))$coefficients["ldust",]; b <- summary(lm(lr~ly+rh+I(rh^2)+tc+ldust+V3))$coefficients["ldust",]; .(slope=round(a[1],3),se=round(a[2],3),slope_with_size=round(b[1],3),se2=round(b[2],3)) },by=site])

## ---- E. Check: the harness gives the published size result on all matched days ----
R0 <- score_sets(Z[site%in%S3],list(size="V3"),B=200,BR=50,label="check"); old <- fread(O("fu_C_paired_intervals.csv"))[added=="+ size"]; k <- merge(R0,old[,.(question,test,site,old=change)],by=c("question","test","site")); cat("\n== Harness check: largest difference from the earlier size results =",k[,max(abs(change-old))],"over",nrow(k),"values\n"); stopifnot(nrow(k)==16,k[,max(abs(change-old))]<1e-8); cat("\nDONE\n")
