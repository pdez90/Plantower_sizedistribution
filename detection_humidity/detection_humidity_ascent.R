# Water-uptake model with the humidity where the PMS5003 detects particles (ASCENT stations). Exploratory, see plan.md.
# Run after the main pipeline: Rscript detection_humidity_ascent.R <main pipeline folder> <output folder>
a <- commandArgs(TRUE); OUT <- normalizePath(a[2]); setwd(file.path(a[1],"ascent_optics_composition"))
source("scripts/model_functions.R"); source("scripts/test_functions.R"); B <- 1000
es <- function(t) 6.1094*exp(17.625*t/(t+243.04)); at <- function(rh,t,td) rh*es(t)/es(td)
RH <- list(`Housing`=z$rh_in,`Outdoor minus 9.7`=z$rh_out-.097,`Detection, +4.8 C`=at(z$rh_in,z$tc_in,z$tc_in-2.7+4.8),`Detection, +3.2 C`=at(z$rh_in,z$tc_in,z$tc_in-2.7+3.2),
  `Detection from outdoor monitor, +4.8 C`=at(z$rh_out,z$tc_out,z$tc_out+4.8),`Detection from outdoor monitor, +3.2 C`=at(z$rh_out,z$tc_out,z$tc_out+3.2),`Outdoor as measured`=z$rh_out)
cat("Hours without outdoor RH or temperature, housing RH used:",sum(is.na(z$rh_out)),sum(is.na(z$tc_out)),"\n"); RH <- lapply(RH,function(v) { v[is.na(v)] <- z$rh_in[is.na(v)]; v })
di <- dry_index(); H <- list(A=NULL); Q <- readRDS(L("daily_R.rds"))$R
for(v in names(RH)) { G <- G_V(kap,sensor_aw(RH[[v]])); r <- resp((di$n+(G-1)*NW)/G,di$k/G,G^(1/3)); H[[v]] <- r }; H$A <- NULL
M <- as.data.table(do.call(cbind,H)); setnames(M,paste(rep(names(H),each=2),c("P","noP"),sep="|")); M <- cbind(z[,.(site,day)],M)[,lapply(.SD,mean),by=.(site,day)]
X <- readRDS(L("hours.rds")); D <- merge(X$D,Q[,.(site,day,`A|P`,`A|noP`,c1=`C|P`,c2=`C: ambient RH minus 9.7|P`)],by=c("site","day")); D <- merge(D,M,by=c("site","day")); D <- merge(D,readRDS(L("daily_state.rds")),by=c("site","day")); D[,ratio:=pa/ref]
stopifnot(D[,max(abs(c1/`Housing|P`-1),abs(c2/`Outdoor minus 9.7|P`-1))]<1e-10)
D3 <- D[site%in%S3][order(factor(site,S3),day)]; print(D3[,.N,by=site]); VN <- names(RH); KEY <- c("A|P","A|noP",as.vector(t(outer(VN,c("P","noP"),paste,sep="|"))))
E <- metrics(D3,KEY); bs <- mclapply(draws(D3,B,201),function(i) metrics(D3[i],KEY),mc.cores=4); stopifnot(all(sapply(bs,is.array))); BA <- array(unlist(bs),c(dim(E),B),c(dimnames(E),list(NULL)))
MS <- c("R2_stations","R2_months","slope","MAE_stations","MAE_months"); SI <- c(S3,"Mean")
val <- function(f) { e <- f(E); q <- apply(matrix(apply(BA,4,f),nrow=length(e)),1,q95); data.table(site=SI,est=e,lo=q[1,],hi=q[2,]) }
grid <- function(g) rbindlist(lapply(MS,function(m) rbindlist(lapply(c("P","noP"),function(p) g(m,p)))))
sg <- function(m) if(m%like%"MAE") -1 else 1     # positive = model C better, except slope
T1 <- grid(function(m,p) rbindlist(lapply(VN,function(v) cbind(measure=m,attenuation=p,humidity=v,val(function(x) sg(m)*(x[m,,paste0(v,"|",p)]-x[m,,paste0("A|",p)]))))))
T2 <- grid(function(m,p) rbindlist(lapply(c("A",VN),function(v) cbind(measure=m,attenuation=p,model=v,val(function(x) x[m,,paste0(v,"|",p)])))))
T3 <- grid(function(m,p) rbindlist(lapply(list(VN[c(3,1)],VN[c(3,2)],VN[c(4,1)],VN[c(5,3)],VN[c(5,2)],VN[c(7,2)]),function(v) cbind(measure=m,attenuation=p,first=v[1],second=v[2],val(function(x) sg(m)*(x[m,,paste0(v[1],"|",p)]-x[m,,paste0(v[2],"|",p)]))))))
o <- fread(O("4_test2_differences.csv"))[comparison=="model minus A"&second=="A|P"&measure%in%MS]
for(k in 1:2) { x <- merge(o[first==c("C|P","C: ambient RH minus 9.7|P")[k]],T1[humidity==VN[k]&attenuation=="P"],by=c("measure","site")); stopifnot(nrow(x)==20); e <- x[,max(abs(est.x-est.y),abs(lo.x-lo.y),abs(hi.x-hi.y))]; cat("largest difference from the published",VN[k],"results:",signif(e,2),"\n"); stopifnot(e<1e-8) }
W <- rbindlist(lapply(VN,function(v) data.table(humidity=v,site=z$site,rh=RH[[v]],g=G_V(kap,sensor_aw(RH[[v]]))^(1/3))))[site%in%S3]; W <- W[,.(mean_rh=100*mean(rh),median_rh=100*median(rh),p95_rh=100*quantile(rh,.95),share_at_limit=mean(rh>.9),median_diameter_growth=median(g)),by=.(humidity,site)]
W <- rbind(W,W[,c(list(site="Mean"),lapply(.SD,mean)),by=humidity,.SDcols=-(1:2)])
sr <- function(d) { n <- names(d)[sapply(d,is.numeric)]; d[,(n):=lapply(.SD,signif,5),.SDcols=n][] }
fwrite(sr(T1),file.path(OUT,"model_C_minus_A.csv")); fwrite(sr(T2),file.path(OUT,"model_values.csv")); fwrite(sr(T3),file.path(OUT,"differences_between_humidities.csv")); fwrite(sr(W),file.path(OUT,"humidity_values.csv"))
f <- function(e,l,h) sprintf("%.3f (%.3f, %.3f)",e,l,h); options(datatable.print.nrows=300)
print(W[,lapply(.SD,function(v) if(is.numeric(v)) round(v,2) else v)])
for(m in MS) { cat("\n#### Model C minus A,",m,"\n"); print(dcast(T1[measure==m][,x:=f(est,lo,hi)],attenuation+factor(humidity,VN)~factor(site,SI),value.var="x")) }
for(m in MS[1:2]) { cat("\n#### Value,",m,"\n"); print(dcast(T2[measure==m][,x:=f(est,lo,hi)],attenuation+factor(model,c("A",VN))~factor(site,SI),value.var="x")) }
cat("\n#### Between humidities\n"); print(T3[site=="Mean"&attenuation=="P"&measure%in%MS[1:2],.(measure,first,second,x=f(est,lo,hi))])
