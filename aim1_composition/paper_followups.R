# paper_followups.R
# Follow-ups for the combined PurpleAir paper, on the matched days of connect_size_composition.R (three sites, V3 response).
#   C  paired intervals for the change in error, and the size of improvement they rule out; four-panel main figure
#   B  is composition an unstable stand-in for size across sites, and does that account for the loss at held-out sites?
#   A  simulated PurpleAir readings from a known response: does "explains the bias but does not improve calibration" appear?
# Run: Rscript paper_followups.R 2>&1 | tee paper_followups_log.txt      ascent_purpleair is only read; writes output/fu_* only
# (sourcing the earlier script's data step also rewrites composition_transfer.R's own outputs, unchanged).
# Written after the connecting analysis was seen, so all of this is follow-up, not pre-planned.
if(!exists("VERSION")) VERSION <- "V3"; PRE <- if(VERSION=="V1") "fuV1_" else "fu_"   # paper_followups_V1.R runs this script with VERSION "V1"
source("./aim1_composition/paper_setup.R"); source(file.path(HERE1,"explain_calibrate_figure.R"))

## ---- C ---------------------------------------------------------------------------------------------------------
cat("\n\n================ C. Paired intervals\n"); B <- 4000; BR <- 1000
wkix <- lapply(IX,function(i) split(i,D$week[i])); draw <- function() lapply(wkix,function(w) unlist(w[sample(length(w),replace=TRUE)],use.names=FALSE))
bs <- mclapply(seq_len(B),function(b) score(OBS,D$lp,D$ly,draw()),mc.cores=NC)
D0 <- copy(D); refit <- mclapply(seq_len(BR),function(b) { ii <- draw(); d <- D0[unlist(ii)]; n <- nrow(d); r <- list()     # weeks redrawn, then every model refitted
  jx <- lapply(setNames(S3,S3),function(s) which(d$site==s)); XQ <- list(Explain=mats(d$ly,d$V3,cbind(d$s_so4,d$s_no3),d),Calibrate=mats(d$lp,d$V3,cbind(d$s_so4,d$s_no3),d)); YQ <- list(Explain=d$lp-d$ly,Calibrate=d$ly)
  for(q in names(XQ)) for(t in TE) { y <- YQ[[q]]; P <- sapply(XQ[[q]],function(x) { p <- rep(NA_real_,n); for(s in S3) { i <- jx[[s]]; if(t==TE[1]) for(m in unique(d$mon[i])) { a <- i[d$mon[i]==m]; tr <- setdiff(i,a); p[a] <- if(length(tr)>12) x[a,,drop=FALSE]%*%fit(x[tr,],y[tr]) else NA } else { tr <- setdiff(seq_len(n),i); w <- sqrt(1/as.vector(table(d$site[tr])[d$site[tr]])); p[i] <- x[i,]%*%fit(x[tr,]*w,y[tr]*w) } }; if(q=="Explain") (p-y)^2 else abs(exp(p)-d$ref) })
    a <- sapply(jx,function(i) { m <- colMeans(P[i,],na.rm=TRUE); if(q=="Explain") { k <- i[!is.na(P[i,1])]; 1-m/mean((y[k]-mean(y[k]))^2) } else m }); r[[paste(q,t)]] <- cbind(a,Mean=rowMeans(a)) }; r },mc.cores=NC)
CC <- rbindlist(lapply(c("Explain","Calibrate"),function(q) rbindlist(lapply(TE,function(t) rbindlist(lapply(c(S3,"Mean"),function(s) rbindlist(lapply(2:4,function(k) { nm <- paste(q,t,sep="|"); off <- if(q=="Explain") 4 else 8; sg <- if(q=="Explain") 1 else -1
  g <- function(a) sg*(a[off+k,s]-a[off+1,s]); v <- vapply(bs,function(z) g(z[[nm]]),0); base <- SC[[nm]][off+1,s]; rf <- q95(vapply(refit,function(z) { z <- z[[paste(q,t)]]; if(q=="Explain") z[k,s]-z[1,s] else z[1,s]-z[k,s] },0))
  data.table(question=q,test=t,site=s,added=MODS[k],measure=if(q=="Explain") "R2" else "MAE",weather_alone=base,with_added=SC[[nm]][off+k,s],change=g(SC[[nm]]),lo=q95(v)[1],hi=q95(v)[2],refit_lo=rf[1],refit_hi=rf[2]) }))))))))
CC[measure=="MAE",`:=`(pct=100*change/weather_alone,pct_lo=100*lo/weather_alone,pct_hi=100*hi/weather_alone,largest_gain_not_ruled_out=pmax(0,hi),pct_hi_refit=100*refit_hi/weather_alone)]
fwrite(CC,O(paste0(PRE,"C_paired_intervals.csv")))
cat("Change in predictive R2 of the log ratio, positive = helps (95% interval, weeks resampled)\n"); print(dcast(CC[measure=="R2"][,cell:=sprintf("%+.2f (%+.2f, %+.2f)",change,lo,hi)],test+factor(added,MODS)~factor(site,c(S3,"Mean")),value.var="cell"))
cat("\nSame, with every model refitted in each resample\n"); print(dcast(CC[measure=="R2"][,cell:=sprintf("(%+.2f, %+.2f)",refit_lo,refit_hi)],test+factor(added,MODS)~factor(site,c(S3,"Mean")),value.var="cell"))
cat("\nReduction in calibration MAE, ug/m3, positive = helps (95% interval, fitted models fixed, weeks resampled)\n"); print(dcast(CC[measure=="MAE"][,cell:=sprintf("%+.3f (%+.3f, %+.3f)",change,lo,hi)],test+factor(added,MODS)~factor(site,c(S3,"Mean")),value.var="cell"))
cat("\nSame, with every model refitted in each resample\n"); print(dcast(CC[measure=="MAE"][,cell:=sprintf("(%+.3f, %+.3f)",refit_lo,refit_hi)],test+factor(added,MODS)~factor(site,c(S3,"Mean")),value.var="cell"))
cat("\nLargest improvement not ruled out, ug/m3 and % of the weather-only MAE (upper 97.5% limit; in brackets with refitting)\n"); print(dcast(CC[measure=="MAE"][,cell:=sprintf("%.3f = %.1f%% [%.1f%%]",largest_gain_not_ruled_out,pmax(0,pct_hi),pmax(0,pct_hi_refit))],test+factor(added,MODS)~factor(site,c(S3,"Mean")),value.var="cell"))
cat("\nWeather-only MAE\n"); print(dcast(unique(CC[measure=="MAE",.(test,site,weather_alone=round(weather_alone,2))]),test~factor(site,c(S3,"Mean")),value.var="weather_alone"))

## Main figure, four panels, linear axes; estimates beyond the left edge are drawn at the edge with their value
explain_calibrate_figure(CC,O(paste0(PRE,"main_figure.png")),7.2,5.6,300)

## ---- B ---------------------------------------------------------------------------------------------------------
cat("\n\n================ B. Is composition an unstable stand-in for size?\n"); S4 <- c(S3,"QueensCollege"); Q <- copy(Z[site%in%S4]); vf <- V3~s_so4+s_no3
cat("Within-site relation: log size response on sulfate and nitrate shares (interval: weeks resampled)\n")
B1 <- rbindlist(lapply(S4,function(s) { d <- Q[site==s]; f <- lm(vf,d); w <- split(seq_len(nrow(d)),d$week); b <- replicate(1000,{x <- d[unlist(w[sample(length(w),replace=TRUE)])]; f <- lm(vf,x); c(coef(f)[2:3],summary(f)$r.squared)}); v <- c(coef(f)[2:3],summary(f)$r.squared); data.table(site=s,days=nrow(d),stat=c("sulfate slope","nitrate slope","R2"),est=v,lo=apply(b,1,q95)[1,],hi=apply(b,1,q95)[2,]) }))
print(dcast(B1[,cell:=sprintf("%.2f (%.2f, %.2f)",est,lo,hi)],site+days~stat,value.var="cell")); fwrite(B1,O(paste0(PRE,"B_size_on_composition.csv")))
cat("\nSize response at one site predicted from composition with the other two sites' relation (three sites)\n")
print(rbindlist(lapply(S3,function(s) { tr <- D[site!=s]; te <- D[site==s]; w <- 1/as.vector(table(tr$site)[tr$site]); environment(vf) <- environment(); p <- predict(lm(vf,tr,weights=w),te); data.table(site=s,mean_error=round(mean(p-te$V3),2),RMSE=round(sqrt(mean((p-te$V3)^2)),2),sd_V3=round(sd(te$V3),2),correlation=round(cor(p,te$V3),2),nitrate_mean=round(mean(te$s_no3),2),nitrate_training_p99=round(quantile(tr$s_no3,.99),2),days_beyond=round(mean(te$s_no3>quantile(tr$s_no3,.99)),2)) })))
mae_t <- function(cols,clip=FALSE,d=D) sapply(S3,function(s) { tr <- d[site!=s]; te <- copy(d[site==s]); if(clip) for(v in c("s_so4","s_no3")) set(te,j=v,value=pmin(pmax(te[[v]],quantile(tr[[v]],.01)),quantile(tr[[v]],.99))); w <- 1/as.vector(table(tr$site)[tr$site]); f <- lm(reformulate(c("lp","rh","I(rh^2)","tc",cols),"ly"),tr,weights=w); mean(abs(exp(predict(f,te))-te$ref)) })
D[,`:=`(so4_r=0,no3_r=0)]; for(s in S3) { i <- IX[[s]]; D[i,`:=`(so4_r=mean(s_so4)+resid(lm(s_so4~V3)),no3_r=mean(s_no3)+resid(lm(s_no3~V3)))] }
B2 <- rbind(weather=mae_t(NULL),composition=mae_t(c("s_so4","s_no3")),`composition and size`=mae_t(c("s_so4","s_no3","V3")),`composition with its size-related part removed within site`=mae_t(c("so4_r","no3_r")),`composition held inside the training range`=mae_t(c("s_so4","s_no3"),TRUE),`sulfate only`=mae_t("s_so4"),`nitrate only`=mae_t("s_no3"))
cat("\nHeld-out-site calibration MAE. If composition failed because it stands in for size, giving the model size should repair it\n"); print(round(cbind(B2,Mean=rowMeans(B2)),2)); fwrite(data.table(model=rownames(B2),B2,Mean=rowMeans(B2)),O(paste0(PRE,"B_transfer_repairs.csv")))
PR <- CJ(train=S4,test=S4)[train!=test]; PR <- rbind(PR,PR)[,set:=rep(c("shares","clipped"),each=.N/2)][,rbindlist(Map(function(a,b,st) { tr <- Q[site==a]; te <- copy(Q[site==b]); xt <- mean(te$s_no3<min(tr$s_no3)|te$s_no3>max(tr$s_no3)|te$s_so4<min(tr$s_so4)|te$s_so4>max(tr$s_so4))
  cen <- function(f,d) { p <- predict(f,d); p }; mis <- sqrt(mean((cen(lm(vf,tr),te)-cen(lm(vf,te),te))^2)); if(st=="clipped") for(v in c("s_so4","s_no3")) set(te,j=v,value=pmin(pmax(te[[v]],min(tr[[v]])),max(tr[[v]])))
  f0 <- lm(ly~lp+rh+I(rh^2)+tc,tr); f1 <- update(f0,.~.+s_so4+s_no3); f2 <- update(f0,.~.+s_so4+s_no3+V3); r <- function(f) sqrt(mean((predict(f,te)-te$ly)^2)); data.table(train=a,test=b,set=st,size_relation_mismatch=mis,share_days_outside=xt,loss=r(f1)-r(f0),loss_with_size=r(f2)-r(f0)) },train,test,set))]
cat("\nOne site to another (four sites, 12 pairs; descriptive only). Loss = added log RMSE from composition\n"); print(r2(PR[set=="shares"][order(-loss)])); fwrite(PR,O(paste0(PRE,"B_site_pairs.csv")))
print(PR[,.(rank_cor_loss_vs_size_mismatch=round(cor(loss,size_relation_mismatch,method="spearman"),2),rank_cor_loss_vs_days_outside=round(cor(loss,share_days_outside,method="spearman"),2),median_loss=round(median(loss),3),median_loss_with_size=round(median(loss_with_size),3)),by=set])
cat("without Rubidoux as either site\n"); print(PR[train!="Rubidoux"&test!="Rubidoux",.(pairs=.N,rank_cor_loss_vs_size_mismatch=round(cor(loss,size_relation_mismatch,method="spearman"),2),median_loss=round(median(loss),3)),by=set])

## ---- A ---------------------------------------------------------------------------------------------------------
cat("\n\n================ A. Simulated sensor with a known response\n"); NSIM <- 500
# Algebra behind calibration: log PA = a*log PM + b*size + e, and log PM = d*size + u (weather held fixed).
# Best estimate of log PM from PA and size gives size the weight (d*var(e) - a*b*var(u)) / (a^2*var(u)+var(e)): two terms of opposite sign when larger particles come with more mass.
cat("Why size gets little weight in calibration: two opposing terms, within site\n")
print(rbindlist(lapply(S3,function(s) { d <- D[site==s]; f <- lm(lp~ly+rh+I(rh^2)+tc+V3,d); h <- lm(ly~rh+I(rh^2)+tc+V3,d); a <- coef(f)["ly"]; b <- coef(f)["V3"]; k <- coef(h)["V3"]; ve <- mean(resid(f)^2); vu <- mean(resid(h)^2); den <- a^2*vu+ve; data.table(site=LB[s],size_effect_on_PA=b,mass_rise_with_size=k,sensor_correction_term=-a*b*vu/den,size_mass_term=k*ve/den,net_weight=(k*ve-a*b*vu)/den,fitted_weight=coef(lm(ly~lp+rh+I(rh^2)+tc+V3,d))["V3"]) }))[,lapply(.SD,function(x) if(is.numeric(x)) round(x,2) else x)])
SIM_SIZING <- if(VERSION=="V1") H$sizing_eff else eff_table1; source(file.path(HERE1,"simulation.R"))
CS <- list(K("1 Known response, everything measured"),K("2 Same, size effect 2.2 times theory (JPL)",g=2.2),K("3 Particles above 0.81 um missed",big=TRUE),K("4 Noisy size and composition data",snoise=1),K("5 Reference noise 10%",ref=.1),K("6 Reference noise 20%",ref=.2),K("7 Cases 3, 4 and 5 together",big=TRUE,snoise=1,ref=.1),
  K("8 Case 1 with a sensor four times less noisy",noise=.25),K("9 Case 1, particle mix unrelated to mass",shuffle=TRUE),K("10 Case 2, particle mix unrelated to mass",g=2.2,shuffle=TRUE),K("11 Fitted response, same at every site",truth="common"),K("12 Fitted response, different at each site",truth="site"),
  K("13 Size matters, composition only stands in",comp=0),K("14 Same, 2.2 times theory",g=2.2,comp=0),K("15 Neither matters, reference noise 10%",truth="weather",ref=.1),K("16 Neither matters, reference noise 20%",truth="weather",ref=.2))
nm <- c(outer(c("size","composition","both"),c("R2 gain, months","R2 gain, sites","MAE cut, months","MAE cut, sites"),function(a,b) paste(b,a,sep=" | ")),"base | R2 months","base | MAE months","base | MAE sites",paste("Explain log RMSE cut, months |",c("size","composition","both")),paste("Calibrate log RMSE cut, months |",c("size","composition","both")))
obs <- { r <- SC; c(r[[1]][6:8,4]-r[[1]][5,4],r[[2]][6:8,4]-r[[2]][5,4],r[[3]][9,4]-r[[3]][10:12,4],r[[4]][9,4]-r[[4]][10:12,4],r[[1]][5,4],r[[3]][9,4],r[[4]][9,4],r[[1]][1,4]-r[[1]][2:4,4],r[[3]][1,4]-r[[3]][2:4,4]) }
A <- rbindlist(lapply(CS,function(cs) { x <- do.call(rbind,mclapply(seq_len(NSIM),function(i) one(cs),mc.cores=NC)); data.table(case=cs$name,stat=nm,median=apply(x,2,median),lo=apply(x,2,q95)[1,],hi=apply(x,2,q95)[2,],observed=obs,share_at_or_below_observed=colMeans(sweep(x,2,obs,"<="))) })); fwrite(A,O(paste0(PRE,"A_simulation.csv")))
A[,cn:=factor(case,vapply(CS,`[[`,"","name"))]
for(p in c("R2 gain, months","MAE cut, months","MAE cut, sites","R2 gain, sites","Explain log RMSE cut, months","Calibrate log RMSE cut, months","base")) { d <- A[startsWith(stat,paste0(p," |"))][,k:=factor(sub(".*\\| ","",stat),unique(sub(".*\\| ","",stat)))]; cat("\n",p," (median and 95% range of ",NSIM," simulations; mean of three sites). Observed: ",paste(unique(d$k),sprintf("%+.3f",unique(d[,.(k,observed)])$observed),collapse=", "),"\n",sep=""); print(dcast(d[,cell:=sprintf("%+.3f (%+.3f, %+.3f)",median,lo,hi)],cn~k,value.var="cell")) }
cat("\nDONE\n")
