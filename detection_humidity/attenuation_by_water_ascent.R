# Attenuation and water uptake, two by two, at the ASCENT stations. Exploratory, see plan_two_by_two.md.
# Run after the main pipeline: Rscript attenuation_by_water_ascent.R <main pipeline folder> <output folder>
a <- commandArgs(TRUE); OUT <- normalizePath(a[2]); setwd(file.path(a[1],"ascent_optics_composition"))
source("scripts/model_functions.R"); source("scripts/test_functions.R"); B <- 1000
es <- function(t) 6.1094*exp(17.625*t/(t+243.04)); at <- function(rh,t,td) rh*es(t)/es(td)
RH <- list(`PurpleAir, +4.8 C`=at(z$rh_in,z$tc_in,z$tc_in-2.7+4.8),`PurpleAir, +3.2 C`=at(z$rh_in,z$tc_in,z$tc_in-2.7+3.2),`Outdoor monitor, +4.8 C`=at(z$rh_out,z$tc_out,z$tc_out+4.8),`Outdoor monitor, +3.2 C`=at(z$rh_out,z$tc_out,z$tc_out+3.2))
RH <- lapply(RH,function(v) { v[is.na(v)] <- z$rh_in[is.na(v)]; v })     # only at stations that are not used below
di <- dry_index(); tv <- as.vector(N%*%vol1(um)); c0 <- csec(um,M0)[,"sca"]
R <- list(A=cbind(N%*%(c0*S_eff(um)*P_fig5(um)),N%*%(c0*S_eff(um)))/tv,Adry=resp(di$n,di$k)); for(v in names(RH)) { G <- G_V(kap,sensor_aw(RH[[v]])); R[[v]] <- resp((di$n+(G-1)*NW)/G,di$k/G,G^(1/3)) }
KEY <- as.vector(t(outer(names(R),c("P","noP"),paste,sep="|"))); M <- do.call(cbind,R); colnames(M) <- KEY; MS <- M*tv; colnames(MS) <- paste0("S:",KEY)      # response per volume, and signal
H <- cbind(z[,.(site,day)],as.data.table(M),as.data.table(MS))[,lapply(.SD,mean),by=.(site,day)]
X <- readRDS(L("hours.rds")); D <- merge(merge(X$D,H,by=c("site","day")),readRDS(L("daily_R.rds"))$R[,.(site,day,a1=`A|P`,a2=`A|noP`)],by=c("site","day")); stopifnot(D[,max(abs(`A|P`/a1-1),abs(`A|noP`/a2-1))]<1e-10)
D <- D[site%in%S3][order(factor(site,S3),day)]; stopifnot(nrow(D)==518); print(D[,.(days=.N,months=uniqueN(mon),weeks=uniqueN(week)),by=site])
## RMSE and R2 for every model: outcome x validation x station
OC <- c("relative bias","ln PurpleAir"); VA <- c("excluded months","new stations"); SI <- c(S3,"Mean")
score <- function(d) { ln <- log(as.matrix(d[,c(KEY,paste0("S:",KEY)),with=FALSE])); met <- cbind(d$rh,d$rh^2,d$tc); IX <- lapply(S3,function(s) which(d$site==s)); FO <- lapply(IX,function(i) lapply(split(i,d$mon[i]),function(te) list(te=te,tr=setdiff(i,te))))
  o <- array(NA_real_,c(2,2,length(KEY),4,2),list(OC,VA,KEY,SI,c("RMSE","R2")))
  for(oc in 1:2) { y <- if(oc==1) d$lr else d$lp; b0 <- if(oc==1) cbind(1,d$ly,met) else cbind(1,met)
    for(k in KEY) { Xm <- cbind(b0,ln[,if(oc==1) k else paste0("S:",k)]); for(s in 1:3) { i <- IX[[s]]; p <- numeric(nrow(d)); for(f in FO[[s]]) p[f$te] <- fitp(Xm,y,f$tr,f$te); e1 <- y[i]-p[i]; tr <- unlist(IX[-s]); n <- table(d$site[tr]); e2 <- y[i]-fitp(Xm,y,tr,i,sqrt(1/as.vector(n[d$site[tr]]))); st <- sum((y[i]-mean(y[i]))^2)
      o[oc,1,k,s,] <- c(sqrt(mean(e1^2)),1-sum(e1^2)/st); o[oc,2,k,s,] <- c(sqrt(mean(e2^2)),1-sum(e2^2)/st) } } }
  o[,,,4,] <- apply(o[,,,1:3,],c(1,2,3,5),mean); o }
E <- score(D); bs <- mclapply(draws(D,B,201),function(i) score(D[i]),mc.cores=4); stopifnot(all(sapply(bs,is.array))); BA <- array(unlist(bs),c(dim(E),B),c(dimnames(E),list(NULL))); cat("missing values in resamples:",sum(is.na(BA)),"\n")
old <- fread(O("4_test2_values.csv"))[measure%in%c("R2_months","R2_stations")&model=="A"&site=="Mean"]; stopifnot(abs(E[1,1,"A|P",4,"R2"]-old[measure=="R2_months"&attenuation=="P",est])<1e-8,abs(E[1,2,"A|noP",4,"R2"]-old[measure=="R2_stations"&attenuation=="noP",est])<1e-8)
cell <- function(oc,va,f,lab) { e <- f(E[oc,va,,,]); q <- apply(apply(BA[oc,va,,,,],4,f),1,q95); cbind(outcome=OC[oc],validation=VA[va],lab,site=SI,est=e,lo=q[1,],hi=q[2,]) |> as.data.table() }
V <- DF <- list(); for(oc in 1:2) for(va in 1:2) { for(k in KEY) for(w in c("RMSE","R2")) V[[length(V)+1]] <- cell(oc,va,function(x) x[k,,w],data.table(model=sub("\\|.*","",k),attenuation=c(P="Figure 5",noP="none")[[sub(".*\\|","",k)]],measure=w))
  for(base in c("A","Adry")) for(v in names(RH)) { m <- c(A=paste0(base,"|P"),B=paste0(base,"|noP"),C=paste0(v,"|P"),D=paste0(v,"|noP")); g <- function(x) x[m,,"RMSE"]
    fs <- list(`B-A`=function(x) g(x)[2,]-g(x)[1,],`C-A`=function(x) g(x)[3,]-g(x)[1,],`D-B`=function(x) g(x)[4,]-g(x)[2,],`D-C`=function(x) g(x)[4,]-g(x)[3,],`(D-C)-(B-A)`=function(x) g(x)[4,]-g(x)[3,]-g(x)[2,]+g(x)[1,])
    for(n in names(fs)) DF[[length(DF)+1]] <- cell(oc,va,fs[[n]],data.table(no_growth_index=c(A="1.52",Adry="dry composition")[[base]],laser_RH=v,comparison=n)) } }
V <- rbindlist(V); DF <- rbindlist(DF); for(x in list(V,DF)) x[,c("est","lo","hi"):=lapply(.SD,function(u) signif(as.numeric(u),5)),.SDcols=c("est","lo","hi")]
V[,model:=c(A="No growth, index 1.52",Adry="No growth, dry composition index")[model]%in%NA |> ifelse(paste("Growth, laser RH from",model),c(A="No growth, index 1.52",Adry="No growth, dry composition index")[model])]
fwrite(V,file.path(OUT,"two_by_two_values.csv")); fwrite(DF,file.path(OUT,"two_by_two_differences.csv"))
f <- function(e,l,h) sprintf("%.3f (%.3f, %.3f)",e,l,h); options(datatable.print.nrows=400,width=250); for(w in c("R2","RMSE")) { cat("\n####",w,", mean of three stations\n"); print(dcast(V[measure==w&site=="Mean"][,x:=f(est,lo,hi)],factor(model,unique(model))+attenuation~factor(outcome,OC)+factor(validation,VA),value.var="x")) }
f <- function(e,l,h) sprintf("%.4f (%.4f, %.4f)",e,l,h); cat("\n#### RMSE differences, negative = first is better\n"); CO <- c("B-A","C-A","D-B","D-C","(D-C)-(B-A)")
print(dcast(DF[site=="Mean"][,x:=f(est,lo,hi)],no_growth_index+factor(laser_RH,names(RH))+factor(comparison,CO)~factor(outcome,OC)+factor(validation,VA),value.var="x"))
cat("\n#### Each station, main version\n"); print(dcast(DF[site!="Mean"&no_growth_index=="1.52"&laser_RH%like%"4.8"][,x:=f(est,lo,hi)],outcome+validation+laser_RH+factor(comparison,CO)~factor(site,S3),value.var="x"))
