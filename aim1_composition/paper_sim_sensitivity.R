# paper_sim_sensitivity.R : do the simulation settings matter? Share of volume above 0.81 um raised to the city median of Wu and Boor (2021), and aerosol-data noise halved
HERE1 <- "./aim1_composition"
source(file.path(HERE1,"paper_setup.R")); NSIM <- 500
V0 <- list(V3=copy(D$V3),V1=copy(D$V1)); f0 <- function(c0) { set.seed(1); quantile(plogis(c0+rnorm(1e6,0,sqrt(.4^2+.45^2))),c(.1,.5,.9)) }
cat("\nShare of volume above 0.81 um, 10th, 50th, 90th percentile: original",round(f0(-1.5),2)," raised",round(f0(qlogis(.28)),2),"\n")
R9 <- rbindlist(lapply(c("V3","V1"),function(v) { D[,V3:=V0[[v]]]; SIM_SIZING <<- if(v=="V1") H$sizing_eff else eff_table1; source(file.path(HERE1,"simulation.R"))
  cs <- list(list(-1.5,K("large particles missed, original share",big=TRUE)),list(qlogis(.28),K("large particles missed, median share 28%",big=TRUE)),list(-1.5,K("aerosol noise, original",snoise=1)),list(-1.5,K("aerosol noise, half",snoise=.5)),list(-1.5,K("three limits, original",big=TRUE,snoise=1,ref=.1)),list(qlogis(.28),K("three limits, share 28%",big=TRUE,snoise=1,ref=.1)),list(qlogis(.28),K("three limits, share 28%, aerosol noise half",big=TRUE,snoise=.5,ref=.1)))
  rbindlist(lapply(cs,function(k) { BIGC <<- k[[1]]; set.seed(7); x <- do.call(rbind,mclapply(seq_len(NSIM),function(i) one(k[[2]]),mc.cores=NC))[,c(1,2,7,8)]; data.table(version=v,case=k[[2]]$name,stat=c("R2 gain, size","R2 gain, composition","MAE cut, size","MAE cut, composition"),median=apply(x,2,median),lo=apply(x,2,q95)[1,],hi=apply(x,2,q95)[2,]) })) }))
fwrite(R9,O("fig_sim_sensitivity.csv")); print(dcast(R9[,cell:=sprintf("%+.3f (%+.3f, %+.3f)",median,lo,hi)],version+factor(case,unique(case))~factor(stat,unique(stat)),value.var="cell")); cat("\nDONE\n")
