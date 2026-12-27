# water_uptake_test.R
# Water-uptake correction of Malings et al. (2020), Eqs. 1-3, on the same days and folds as the manuscript's calibration models.
# Models, comparisons and decision rule: water_uptake_plan.md, written before this was run.
# Run: Rscript water_uptake_test.R <Plantower_size folder> <output folder>
# Reads ascent_purpleair/output/merged_hourly.parquet and aim1_composition/output/baseline_pred_*.csv (to check that M1 and M3 are reproduced).
suppressPackageStartupMessages({library(data.table); library(parallel)})
a <- commandArgs(TRUE); ROOT <- a[1]; OUT <- a[2]; options(width=200); RNGkind("L'Ecuyer-CMRG"); NC <- max(1,detectCores()-1); BR <- 1000
rd <- function(f) as.data.table(if(requireNamespace("arrow",quietly=TRUE)) arrow::read_parquet(f) else nanoparquet::read_parquet(f))
S5 <- c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville"); S3 <- S5[1:3]
KAP <- c(org=.15,so4=.5,no3=.6,nh4=.5); KFIX <- .30; DENS <- c(org=1.4,so4=1.75,no3=1.75,nh4=1.75); RHMAX <- .95

## Hourly data: same quality control as composition_transfer.R
m <- rd(file.path(ROOT,"ascent_purpleair/output/merged_hourly.parquet"))[site%in%S5]; m[,pa:=(pa_cf1_a+pa_cf1_b)/2]
hl <- m[pa_n_readings>=23&!is.na(pa),.(fail=mean(pa_ab_fail%in%TRUE)),by=.(site,station)]
m <- m[pa_n_readings>=23&!is.na(pa)&!(pa_ab_fail%in%TRUE)][hl[fail<=.10,.(site,station)],on=.(site,station),nomatch=0]
g <- m$acsm_qc%in%1; for(v in list(c("org","organics"),c("so4","sulfate"),c("no3","nitrate"),c("nh4","ammonium"))) set(m,j=v[1],value=fifelse(g,m[[paste0("acsm_",v[2],"_STP_ug_m3")]],NA_real_))
h <- m[,.(pa=median(pa),rh=median(pa_rh,na.rm=TRUE)/100,tc=median(pa_temp_c,na.rm=TRUE),ref=ref_pm25[1],org=org[1],so4=so4[1],no3=no3[1],nh4=nh4[1]),by=.(site,hour,day=as.integer(local_std_day))]
h <- h[!is.na(pa)&!is.na(ref)&is.finite(rh)&is.finite(tc)]
mn <- function(x) if(all(is.na(x))) NA_real_ else max(mean(x,na.rm=TRUE),0)
D <- h[,.(hours=.N,hc=sum(!is.na(org)&!is.na(so4)&!is.na(no3)),hn=sum(!is.na(nh4)),pa=mean(pa),ref=mean(ref),rh=mean(rh),tc=mean(tc),org=mn(org),so4=mn(so4),no3=mn(no3),nh4=mn(nh4)),by=.(site,day)]
D <- D[hours>=18&hc>=18&pa>=1&ref>=1][,nr:=org+so4+no3][nr>.2]
cat("Days without ammonium on >=18 h:",D[hn<18|is.na(nh4),.N],"of",nrow(D),"\n"); stopifnot(!anyNA(D$nh4))
D[,`:=`(s_so4=so4/nr,s_no3=no3/nr)]
kap <- function(d,w) { M <- t(t(as.matrix(d[,.(org,so4,no3,nh4)]))/w); drop(M%*%KAP)/rowSums(M) }
D[,`:=`(k_mass=kap(D,rep(1,4)),k_vol=kap(D,DENS))]
## Growth factor and corrected PurpleAir (each hour, then the mean over the day's hours)
aw <- function(rh,tc) rh/exp(4*.072*.018/(1000*8.314*(tc+273.15)*200e-9)); gf <- function(k,rh,tc) { w <- aw(pmin(rh,RHMAX),tc); 1+k*w/(1-w) }
h <- merge(h,D[,.(site,day,k_mass,k_vol)],by=c("site","day"))
P <- h[,.(d=mean(pa/gf(k_mass,rh,tc)),f=mean(pa/gf(KFIX,rh,tc)),d_amb=mean(pa/gf(k_mass,rh+.097,tc-2.7)),f_amb=mean(pa/gf(KFIX,rh+.097,tc-2.7)),d_vol=mean(pa/gf(k_vol,rh,tc)),hrs_cap=mean(rh>RHMAX),hrs_cap_amb=mean(rh+.097>RHMAX)),by=.(site,day)]
D <- merge(D,P,by=c("site","day")); D[,`:=`(lp=log(pa),ly=log(ref),week=floor((day+3)/7),dt=as.Date(day,origin="1970-01-01"))][,mon:=format(dt,"%Y-%m")][,sea:=fcase(month(dt)%in%5:9,"summer",month(dt)%in%c(11,12,1,2,3),"winter",default="other")]
pm <- fread(file.path(ROOT,"aim1_composition/output/baseline_pred_months.csv")); ps <- fread(file.path(ROOT,"aim1_composition/output/baseline_pred_stations.csv"))
G5 <- D[order(factor(site,S5),day)]; C <- D[site%in%S3][paste(site,day)%in%paste(pm$site,pm$day)][order(factor(site,S3),day)]
stopifnot(nrow(G5)==1176,nrow(C)==533,max(abs(G5$ref-ps[order(factor(site,S5),day)]$ref))<1e-6)
cat("\nMedian hygroscopicity, growth correction and share of hours at the RH cap\n"); print(G5[,.(days=.N,kappa=round(median(k_mass),3),k05=round(quantile(k_mass,.05),3),k95=round(quantile(k_mass,.95),3),RH=round(median(rh),2),PA_over_f=round(median(d/pa),2),PA_over_f_fixed=round(median(f/pa),2),r_log=round(cor(log(d),log(f)),4),med_abs_pct_diff=round(100*median(abs(d/f-1)),1),p95_abs_pct_diff=round(100*quantile(abs(d/f-1),.95),1),cap=round(mean(hrs_cap),3),cap_amb=round(mean(hrs_cap_amb),3)),by=site])

## Models: kind "phys" = ref ~ x (ug/m3); "log" = ln(ref) ~ ln(x)+RH+RH2+T [+ fractions]
MD <- list(M1=list("log","pa",0),M3=list("log","pa",1),`W-daily`=list("log","d",0),`W-fixed`=list("log","f",0),`P-daily`=list("phys","d"),`P-fixed`=list("phys","f"),
  `P-raw`=list("phys","pa"),`W-daily ambient`=list("log","d_amb",0),`W-fixed ambient`=list("log","f_amb",0),`P-daily ambient`=list("phys","d_amb"),`P-fixed ambient`=list("phys","f_amb"),`W-daily volume`=list("log","d_vol",0),`P-daily volume`=list("phys","d_vol"))
SEA <- list(`P-daily seasonal`=list("sea","d"),`P-fixed seasonal`=list("sea","f"))
xm <- function(d,z) switch(z[[1]],log=cbind(1,log(d[[z[[2]]]]),d$rh,d$rh^2,d$tc,if(z[[3]]) cbind(d$s_so4,d$s_no3)),phys=cbind(1,d[[z[[2]]]]),sea={ v <- d[[z[[2]]]]; s <- sapply(c("summer","winter","other"),function(k) as.numeric(d$sea==k)); cbind(s,s*v) })
pred <- function(d,MD,test,minn=0) { sapply(MD,function(z) { X <- xm(d,z); lg <- z[[1]]=="log"; y <- if(lg) d$ly else d$ref; p <- rep(NA_real_,nrow(d))
  for(s in unique(d$site)) { i <- which(d$site==s)
    if(test=="months") for(mo in unique(d$mon[i])) { te <- i[d$mon[i]==mo]; tr <- setdiff(i,te); if(length(tr)<=minn) next; p[te] <- X[te,,drop=FALSE]%*%.lm.fit(X[tr,],y[tr])$coefficients }
    else { tr <- setdiff(seq_len(nrow(d)),i); w <- sqrt(1/as.vector(table(d$site[tr])[d$site[tr]])); p[i] <- X[i,]%*%.lm.fit(X[tr,]*w,y[tr]*w)$coefficients } }
  if(lg) exp(p) else p }) }
mae <- function(d,P,S) { a <- sapply(S,function(s) colMeans(abs(P[d$site==s,,drop=FALSE]-d$ref[d$site==s]),na.rm=TRUE)); cbind(a,Mean=rowMeans(a)) }
Pm <- pred(C,MD,"months"); Ps <- pred(G5,c(MD,SEA),"stations")
o <- function(p,S) p[order(factor(site,S),day)]; chk <- c(max(abs(Pm[,"M1"]-o(pm,S3)[["Linear|M1"]])),max(abs(Pm[,"M3"]-o(pm,S3)[["Linear|M3"]])),max(abs(Ps[,"M1"]-o(ps,S5)[["Linear|M1"]])),max(abs(Ps[,"M3"]-o(ps,S5)[["Linear|M3"]])))
cat("\nLargest difference from the manuscript's M1 and M3 predictions (ug/m3):",signif(chk,2),"\n"); stopifnot(chk<1e-6)
em <- mae(C,Pm,S3); es <- mae(G5,Ps,S5); cat("\nMAE, excluded months\n"); print(round(em,3)); cat("\nMAE, excluded stations\n"); print(round(es,3))
cat("\nNegative predictions (P models):",colSums(Ps[,grep("^P",colnames(Ps))]<0),"\n")
draw <- function(d,S,n,seed) { set.seed(seed); wk <- lapply(S,function(s) { i <- which(d$site==s); split(i,d$week[i]) }); lapply(1:n,function(b) unlist(lapply(wk,function(w) unlist(w[sample.int(length(w),replace=TRUE)],use.names=FALSE)))) }
D1 <- draw(C,S3,BR,21); D2 <- draw(G5,S5,BR,22)
R1 <- mclapply(D1,function(i) { z <- C[i]; mae(z,pred(z,MD,"months",40),S3) },mc.cores=NC); R2 <- mclapply(D2,function(i) { z <- G5[i]; mae(z,pred(z,c(MD,SEA),"stations"),S5) },mc.cores=NC); stopifnot(all(sapply(R1,is.matrix)),all(sapply(R2,is.matrix)))
q <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE)
CP <- list(c("W-daily","M1"),c("W-daily","W-fixed"),c("P-daily","P-fixed"),c("W-daily","M3"),c("P-daily","M1"),c("P-fixed","P-raw"),c("W-daily ambient","M1"),c("W-daily ambient","W-fixed ambient"),c("P-daily ambient","P-fixed ambient"),c("P-daily ambient","M1"),c("W-daily volume","M1"),c("P-daily volume","P-fixed"),c("P-daily seasonal","P-fixed seasonal"),c("P-daily seasonal","M1"))
A <- rbindlist(lapply(c("months","stations"),function(t) { e <- if(t=="months") em else es; R <- if(t=="months") R1 else R2; rbindlist(lapply(CP,function(p) if(all(p%in%rownames(e))) { r <- rbindlist(lapply(colnames(e),function(s) { b <- q(sapply(R,function(x) x[p[2],s]-x[p[1],s])); data.table(test=t,model=p[1],against=p[2],site=s,MAE_model=e[p[1],s],MAE_against=e[p[2],s],reduction=e[p[2],s]-e[p[1],s],lo=b[1],hi=b[2]) })); if(t=="stations") { k <- setdiff(S5,"Rubidoux"); f <- function(x) mean(x[p[2],k]-x[p[1],k]); b <- q(sapply(R,f)); r <- rbind(r,data.table(test=t,model=p[1],against=p[2],site="Mean without Rubidoux",MAE_model=mean(e[p[1],k]),MAE_against=mean(e[p[2],k]),reduction=f(e),lo=b[1],hi=b[2])) }; r })) }))
fwrite(A,file.path(OUT,"water_uptake_comparisons.csv")); fwrite(rbind(data.table(test="months",model=rownames(em),em,QueensCollege=NA,Lawrenceville=NA),data.table(test="stations",model=rownames(es),es),fill=TRUE),file.path(OUT,"water_uptake_mae.csv"))
cat("\nReduction in MAE (positive = first model better), refitted 95% interval\n"); A[,x:=sprintf("%+.3f (%+.3f, %+.3f)",reduction,lo,hi)]; for(t in c("months","stations")) { cat("\n##",t,"\n"); print(dcast(A[test==t],factor(paste(model,"vs",against),unique(paste(model,"vs",against)))~factor(site,c(S5,"Mean","Mean without Rubidoux")),value.var="x")) }
cat("\nDecision rule, primary comparisons\n"); print(A[site=="Mean"&paste(model,against)%in%c("W-daily M1","W-daily W-fixed","P-daily P-fixed"),.(test,model,against,reduction=round(reduction,3),lo=round(lo,3),hi=round(hi,3),improves=lo>0)]); cat("DONE\n")
