# composition_transfer.R
# Does aerosol composition improve a PurpleAir PM2.5 calibration at a site left out of the fit?
# Run: Rscript composition_transfer.R    Reads ascent_purpleair/output/merged_hourly.parquet (read only) and two JPL files in this folder.
#
# Choices fixed before any model was fitted
#  - PurpleAir = mean of CF=1 channels; hours need >= 23 readings and pass the JPL A/B rule. A sensor failing it in > 10% of hours is left out.
#  - Main: median of the healthy sensors at the station each hour. Check: the ASCENT-named sensor alone.
#  - RH and temperature are the PurpleAir's own, so every site is treated alike. Check: EPA RH and temperature.
#  - Days are local standard days with >= 18 complete hours. Days with PurpleAir or reference PM2.5 < 1 ug/m3 are left out.
#  - Composition enters only as shares of measured species, never divided by reference PM2.5, so it cannot correlate with error by construction.
#      core shares: sulfate and nitrate over (organics + sulfate + nitrate); organics is the remainder.
#      full shares: BC and dust over (organics + sulfate + nitrate + BC + dust).
#  - Model: log(reference) ~ log(PurpleAir) + RH + RH^2 + T [+ shares]. Sites get equal weight in every fit.
#  - Score: mean absolute error (MAE) at the site left out. Intervals resample whole weeks.
source("./aim1_composition/composition_data.R")
dir.create(file.path(HERE,"output"),showWarnings=FALSE)
KS <- c("Uncorrected","EPA correction",names(F)); BASE <- "+ humidity, temp."; CORE <- "+ core composition"; FULL <- "+ full composition"

runset <- function(D,lab,full=TRUE) {
  cat("\n\n######",lab,"\n"); k <- if(full) D[!is.na(s_bc)&!is.na(s_dust)] else D
  cat("days with core composition:\n"); print(D[,.(days=.N,weeks=uniqueN(week),first=as.Date(min(day)),last=as.Date(max(day)),ratio=round(median(pa/ref),2),ref=round(median(ref),1),rh=round(median(rh),2),so4=round(median(s_so4),2),no3=round(median(s_no3),2),bc=round(median(s_bc,na.rm=TRUE),2),dust=round(median(s_dust,na.rm=TRUE),2),n_full=sum(!is.na(s_bc)&!is.na(s_dust))),by=site])
  s <- unique(D$site); Fk <- F; if(!full||k[,.N,by=site][,min(N)]<20||uniqueN(k$site)<length(s)) { F <<- F[1:3]; k <- D; full <- FALSE; cat("full composition not run in this set\n") }
  P <- loso(D,s); P1 <- if(full) loso(k,s) else NULL                          # core on all its days; full and core again on the days that have everything
  if(!full) { t <- sc(P,setdiff(KS,FULL)); G <- gain(P,BASE,CORE,s) } else { P[,(FULL):=NULL]; t <- sc(P,setdiff(KS,FULL)); G <- gain(P,BASE,CORE,s) }
  cat("\nMAE at the site left out\n"); print(r2(dcast(t,factor(model,KS)~site,value.var="MAE")[,Mean:=rowMeans(.SD),.SDcols=s]))
  cat("\nBias at the site left out\n"); print(r2(dcast(t,factor(model,KS)~site,value.var="bias")))
  cat("\nReduction in MAE (positive = composition helps)\n"); print(r2(G))
  out <- list(score=t[,set:=lab],gain=G[,set:=lab],P=P)
  if(full) { t1 <- sc(P1,KS); G1 <- rbind(gain(P1,BASE,CORE,s),gain(P1,BASE,FULL,s)); cat("\nDays with BC and dust too, MAE\n"); print(r2(dcast(t1,factor(model,KS)~site,value.var="MAE")[,Mean:=rowMeans(.SD),.SDcols=s])); print(r2(G1)); out$gain <- rbind(out$gain,G1[,set:=paste(lab,"(days with BC and dust)")]); out$score <- rbind(out$score,t1[,set:=paste(lab,"(days with BC and dust)")]); out$P1 <- P1 }
  F <<- Fk; out }

main <- daily(m,"pa_rh","pa_temp_c"); R <- list(main=runset(main,"Main"))
R$named <- runset(daily(m[pa_ascent_named==TRUE],"pa_rh","pa_temp_c"),"ASCENT-named sensor only",full=FALSE)
R$epa <- runset(daily(m[site!="QueensCollege"],"epa_rh","epa_temp_c"),"EPA humidity and temperature, no Queens College",full=FALSE)
R$hi <- runset(main[ref>=5],"Reference >= 5 ug/m3",full=FALSE)
R$opt <- runset(main[site%in%c("SouthDeKalb","QueensCollege","Lawrenceville")],"Optical-reference sites only",full=FALSE)

## Placebo: shuffle composition between days within each site
cat("\n\n###### Placebo: core shares shuffled among days within each site\n")
plc <- replicate(200,{ z <- copy(main); z[,c("s_so4","s_no3"):=.SD[sample(.N)],by=site,.SDcols=c("s_so4","s_no3")]; P <- loso(z); mean(P[,.(v=mean(abs(get(BASE)-ref)-abs(get(CORE)-ref))),by=site]$v) })
cat("mean reduction in MAE, 2.5/50/97.5%:",round(quantile(plc,c(.025,.5,.975)),3),"\n")

## Local calibration (whole months held out within the site): what is achievable without transfer
cat("\n\n###### Local calibration, months held out within each site\n")
loc <- copy(main)[,mon:=format(as.Date(day),"%Y-%m")]; LK <- c(BASE,CORE); for(k in LK) loc[,(k):=NA_real_]
for(s in SITES) for(mo in unique(loc[site==s,mon])) { i <- which(loc$site==s&loc$mon==mo); tr <- loc[site==s&mon!=mo]; if(uniqueN(tr$mon)>=2) for(k in LK) set(loc,i,k,fitp(F[[k]],tr,loc[i])) }
lt <- sc(loc[!is.na(get(BASE))],LK); print(r2(dcast(lt,factor(model,KS)~site,value.var="MAE")))

## Coefficients within each site: same sign everywhere?
cat("\n\n###### Core share coefficients fitted within each site (log scale; weekly-clustered SE)\n")
cf <- rbindlist(lapply(SITES,function(s) { d <- main[site==s]; f <- lm(as.formula(paste("ly~",F[[CORE]])),d); X <- model.matrix(f); u <- rowsum(X*resid(f),d$week); B <- solve(crossprod(X)); V <- B%*%crossprod(u)%*%B; n <- c("s_so4","s_no3"); data.table(site=s,term=n,est=coef(f)[n],se=sqrt(diag(V))[n]) })); print(r2(cf))

## JPL (Pasadena, SPARTAN gravimetric filters) as an outside test: nothing from JPL is used in the fit
cat("\n\n###### Five ASCENT sites applied to JPL filter days\n")
j <- fread(file.path(HERE,"jpl_purpleair_filter_composition_days.csv")); jm <- fread(file.path(HERE,"jpl_daily_purpleair_met.csv"))
j[,day:=as.integer(as.Date(t0))]; jm[,day:=as.integer(as.Date(day))]; j <- merge(j[,.(day,pa,ref=M,org=f_OM,so4,no3,bc=f_BC)],jm[,.(day,rh=pa_rh/100,tc=(pa_tF-32)*5/9)],by="day")
J <- j[pa>=1&ref>=1][,`:=`(site="JPL",nr=org+so4+no3)][,`:=`(s_so4=so4/nr,s_no3=no3/nr,lp=log(pa),ly=log(ref),week=floor((day+3)/7))]
for(k in names(F)[1:3]) J[,(k):=fitp(F[[k]],main,J)]; J[,`EPA correction`:=.524*pa-8.62*rh+5.75][,Uncorrected:=pa]
js <- sc(J,setdiff(KS,FULL)); print(r2(js)); jg <- gain(J,BASE,CORE,"JPL")[1]; print(r2(jg)); R$jpl <- list(score=js[,set:="JPL outside test"],gain=jg[,set:="JPL outside test"])

fwrite(rbindlist(lapply(R,`[[`,"score"),fill=TRUE),O("transfer_scores.csv")); fwrite(rbindlist(lapply(R,`[[`,"gain"),fill=TRUE),O("transfer_gain.csv")); fwrite(cf,O("site_coefficients.csv")); fwrite(main,O("daily_input.csv"))

## Figure
lab <- c(Rubidoux="Rubidoux (BAM)",LookRock="Look Rock (TEOM)",SouthDeKalb="South DeKalb (T640X)",QueensCollege="Queens College (T640)",Lawrenceville="Lawrenceville (T640X)",JPL="JPL (filters)",`Mean of sites`="Mean of five ASCENT sites")
S <- rbind(R$main$score[set=="Main"&model%in%c(BASE,CORE)],js[model%in%c(BASE,CORE)])[,.(site,model,MAE)]; S[,site:=factor(lab[site],rev(lab[1:6]))]
p <- ggplot(S,aes(MAE,site))+geom_line(aes(group=site),colour="grey65",linewidth=.7)+geom_point(aes(shape=model,fill=model),size=3.4,colour="#1f4e79")+
  scale_shape_manual(values=c(21,21),breaks=c(BASE,CORE),labels=c("PurpleAir + humidity, temperature","... + composition"))+scale_fill_manual(values=c("white","#1f4e79"),breaks=c(BASE,CORE),labels=c("PurpleAir + humidity, temperature","... + composition"))+
  scale_x_continuous(limits=c(0,NA),expand=expansion(c(0,.06)))+labs(x="Mean absolute error at the site left out (ug/m3)",y=NULL,shape=NULL,fill=NULL,title="Error when each site is left out of the fit")+
  theme_classic(base_size=12)+theme(legend.position="bottom",panel.grid.major.x=element_line(colour="grey92"),plot.title=element_text(size=12))
ggsave(O("composition_transfer.png"),p,width=7,height=4,dpi=300)
cat("\nDONE\n")
