# connect_size_composition.R
# Weather, + size, + composition, + both, on identical days, sensors, weather inputs and outcome.
# Run: Rscript connect_size_composition.R      ascent_purpleair is only read. Everything is written to aim1_composition/output/connect_*.
#
# Two questions, scored on the same quantity, log(PurpleAir / reference), so that their errors can be compared directly:
#   EXPLAIN    log(PA/ref) ~ log(ref) + RH + RH^2 + T [+ size] [+ composition]     needs the reference, so it cannot correct a sensor
#   CALIBRATE  log(ref)    ~ log(PA)  + RH + RH^2 + T [+ size] [+ composition]     usable as a correction; its implied log ratio is log(PA) - prediction
# Three tests: fit (same days), months held out within a site, site held out (other sites pooled with equal weight).
# Size = log of the daily mean predicted response, V3 (Table 1 sizing efficiency, Figure 5 roll-off). Sensitivity: V1 (Eq. 16, no roll-off).
# Composition = sulfate and nitrate shares of organics + sulfate + nitrate. Sensitivity: black carbon share added.
# Already known when this was written: composition_transfer.R, followup_checks.R, size_response_versions.R, and the nested models E in ascent_purpleair/mechanism.
source("./aim1_composition/matched_days.R")

W0 <- "rh+I(rh^2)+tc"; MODS <- c("Weather","+ size","+ composition","+ both"); FR <- c("Explain","Calibrate"); TS <- c("Fit","Months held out","Site held out")
forms <- function(sz,cp) c(Weather="",`+ size`=paste0("+",sz),`+ composition`=paste0("+",cp),`+ both`=paste0("+",sz,"+",cp))
rmse <- function(e) sqrt(mean(e^2)); q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE)

run <- function(D,lab,sites=S3,sz="V3",cp="s_so4+s_no3",show=TRUE) {
  D <- D[site%in%sites]; fx <- forms(sz,cp); res <- list(); dif <- list()
  for(fr in FR) { f <- lapply(fx,function(a) as.formula(if(fr=="Explain") paste("lr~ly+",W0,a) else paste("ly~lp+",W0,a))); err <- function(p,te) if(fr=="Explain") p-te$lr else (te$lp-p)-te$lr
    X <- lapply(f,function(g) model.matrix(g,D)); y <- if(fr=="Explain") D$lr else D$ly; er <- function(p,i) if(fr=="Explain") p-D$lr[i] else (D$lp[i]-p)-D$lr[i]
    E <- setNames(lapply(TS,function(t) { M <- sapply(MODS,function(k) { e <- rep(NA_real_,nrow(D)); x <- X[[k]]
        for(st in sites) { i <- which(D$site==st)
          if(t=="Fit") e[i] <- er(as.vector(x[i,]%*%.lm.fit(x[i,],y[i])$coefficients),i)
          else if(t=="Site held out") { j <- which(D$site!=st); w <- sqrt(1/table(D$site[j])[D$site[j]]); w <- as.vector(w); e[i] <- er(as.vector(x[i,]%*%.lm.fit(x[j,]*w,y[j]*w)$coefficients),i) }
          else for(mo in unique(D$mon[i])) { a <- i[D$mon[i]==mo]; b <- setdiff(i,a); if(uniqueN(D$mon[b])>=2) e[a] <- er(as.vector(x[a,,drop=FALSE]%*%.lm.fit(x[b,],y[b])$coefficients),a) } }
        e }); M }),TS)
    for(t in TS) { M <- E[[t]]; stopifnot(!anyNA(M)); bs <- list(); pt <- list()
      for(st in sites) { i <- which(D$site==st); wk <- split(i,D$week[i])
        stat <- function(j,refit=FALSE) sapply(MODS,function(k) { e <- if(refit) { x <- X[[k]][j,]; er(as.vector(x%*%.lm.fit(x,y[j])$coefficients),j) } else M[j,k]; rmse(e) })
        pt[[st]] <- stat(i); bs[[st]] <- t(replicate(B,stat(unlist(wk[sample(length(wk),replace=TRUE)]),t=="Fit")))
        mae <- sapply(MODS,function(k) if(fr=="Calibrate") mean(abs(exp(D$ly[i]-M[i,k])-D$ref[i])) else NA)   # error in log ratio = -(error in log reference)
        res[[length(res)+1]] <- data.table(set=lab,question=fr,test=t,site=st,days=length(i),model=MODS,rmse_log=pt[[st]],R2=1-colSums(M[i,]^2)/sum((D$lr[i]-mean(D$lr[i]))^2),MAE=mae) }
      pt$Mean <- Reduce(`+`,pt[sites])/length(sites); bs$Mean <- Reduce(`+`,bs[sites])/length(sites)
      for(st in c(sites,"Mean")) for(v in list(c("Weather","+ size"),c("Weather","+ composition"),c("Weather","+ both"),c("+ size","+ both"),c("+ composition","+ both"))) { g <- bs[[st]][,v[1]]-bs[[st]][,v[2]]; dif[[length(dif)+1]] <- data.table(set=lab,question=fr,test=t,site=st,from=v[1],to=v[2],cut=pt[[st]][[v[1]]]-pt[[st]][[v[2]]],lo=q95(g)[1],hi=q95(g)[2]) } } }
  res <- rbindlist(res); dif <- rbindlist(dif); o <- c(sites,"Mean")
  if(show) { res2 <- rbind(res,res[,c(list(site="Mean"),lapply(.SD,mean)),by=.(set,question,test,model),.SDcols=c("days","rmse_log","R2","MAE")],fill=TRUE)
    cat("\n\n######",lab,"\n"); for(v in c("R2","rmse_log","MAE")) { cat("\n",c(R2="R2 of log(PurpleAir/reference) around the site's own mean (negative = worse than knowing that mean)",rmse_log="RMSE of log(PurpleAir/reference)",MAE="MAE of corrected PM2.5, ug/m3 (Calibrate only)")[[v]],"\n"); print(r2(dcast(res2[!is.na(get(v))],factor(question,FR)+factor(test,TS)+factor(model,MODS)~factor(site,o),value.var=v)),nrows=40) } }
  cat("\n",lab,": cut in RMSE of log ratio, positive = helps (95% interval, weeks resampled)\n"); d <- if(show) copy(dif) else dif[from=="Weather"]; print(dcast(d[,cell:=sprintf("%+.3f (%+.3f, %+.3f)",cut,lo,hi)],factor(question,FR)+factor(test,TS)+factor(paste(to,"vs",from),unique(paste(to,"vs",from)))~factor(site,o),value.var="cell"),nrows=60)
  list(res,dif) }

O1 <- list(run(Z,"Main, V3"),run(Z,"Eq. 16 response, V1",sz="V1",show=FALSE),run(Zn,"ASCENT-named sensor, V3",show=FALSE),run(Z[!mon%in%c("2024-07","2024-08")],"Without July and August 2024, V3",show=FALSE),run(Z[hb>=18&is.finite(bcs)],"Black carbon share added, V3",cp="s_so4+s_no3+bcs",show=FALSE))
ex <- cnt(Z)[days>=30&months>=3,site]; if(length(ex)>3) O1 <- c(O1,list(run(Z,paste("All sites with 30+ matched days, V3 (",length(ex),"sites )"),sites=as.character(ex))))
O1 <- c(O1,list(run(Z[site!="Rubidoux"],"Without Rubidoux, V3",sites=setdiff(S3,"Rubidoux"),show=FALSE)))
A <- rbindlist(lapply(O1,`[[`,1)); G <- rbindlist(lapply(O1,`[[`,2)); fwrite(A,O("connect_scores.csv")); fwrite(G,O("connect_gains.csv")); fwrite(Z[site%in%S3],O("connect_days.csv"))

## Figure: cut in error from adding size, composition or both
lb <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",Mean="Mean of three"); g <- G[set=="Main, V3"&from=="Weather"]
g[,`:=`(site=factor(lb[site],rev(lb)),to=factor(sub("\\+ ","",to),c("size","composition","both"),c("Size","Composition","Both")),test=factor(test,TS,c("Same days as the fit","Months held out","Site held out")),question=factor(question,FR,c("Explains the bias\n(reference known)","Calibrates the sensor\n(PurpleAir only)")))]
p <- ggplot(g,aes(100*cut,site,colour=to,shape=to))+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_linerange(aes(xmin=100*lo,xmax=100*hi),position=position_dodge(width=-.65),linewidth=.6)+geom_point(position=position_dodge(width=-.65),size=2)+
  facet_grid(question~test,scales="free_x")+scale_colour_manual(values=c("#D55E00","#1f4e79","grey35"))+scale_shape_manual(values=c(16,17,15))+scale_x_continuous(trans=scales::pseudo_log_trans(sigma=2),breaks=c(-80,-20,-5,-2,0,2,5))+labs(x="Cut in error of log(PurpleAir/reference), x100 (right of zero = helps); axis compressed away from zero",y=NULL,colour="Added to weather",shape="Added to weather")+
  theme_bw(base_size=9)+theme(legend.position="bottom",panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),strip.background=element_rect(fill="grey95",colour=NA),axis.text=element_text(size=8,colour="black"),strip.text=element_text(size=8.5))
ggsave(O("connect_size_composition.png"),p,width=7.2,height=5,dpi=300); cat("\nDONE\n")
