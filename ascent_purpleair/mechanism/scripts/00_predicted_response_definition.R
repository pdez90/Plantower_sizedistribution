source(if(file.exists("sensor_key.R")) "sensor_key.R" else "../sensor_key.R") # sensor("M001") gives the sensor number of a code; the numbers are not published
# 00_predicted_response_definition.R: slope of the daily PurpleAir/reference ratio on predicted response, as defined in bias_vs_size.R.
# Rebuilds the same days (same filters), checks R2 against output/bias_r2_by_size.csv, adds slopes with whole-week bootstrap intervals.
suppressPackageStartupMessages(library(data.table)); set.seed(1); options(width=200)
OUT <- "./ascent_purpleair"; source(file.path(OUT,"scripts/size_helpers.R"))
PR <- c(Rubidoux=sensor("M119"),LookRock=sensor("M168"),SouthDeKalb=sensor("M145"))
m <- as.data.table(arrow::read_parquet(file.path(OUT,"output/merged_hourly.parquet"),col_select=c("site","station","hour","local_std_day","pa_n_readings","pa_cf1_a","pa_cf1_b","pa_ab_fail","smps_qc","smps_month_plausible","size_smd_010_081","size_smd_025_081","size_pred","size_pred_limit","ref_pm25","epa_rh")))[station%in%PR]
m[,`:=`(pa=(pa_cf1_a+pa_cf1_b)/2,day=as.integer(local_std_day))][,week:=floor((day+3)/7)]
d <- m[pa_n_readings>=23&!is.na(pa)&pa_ab_fail%in%FALSE&smps_qc==1&is.finite(size_smd_010_081)&is.finite(size_smd_025_081)&smps_month_plausible%in%TRUE&!is.na(ref_pm25)&!is.na(epa_rh),
  .(n=.N,pa=mean(pa),ref=mean(ref_pm25),rh=mean(epa_rh),pred=mean(size_pred),pred_limit=mean(size_pred_limit)),by=.(site,day,week)][n>=18&ref>0][,ratio:=pa/ref]
old <- fread(file.path(OUT,"output/bias_r2_by_size.csv"))[set=="Daily"&bias=="ratio"]
res <- rbindlist(lapply(names(PR),function(s) rbindlist(lapply(c("pred","pred_limit"),function(v) { x <- d[site==s]; x[,z:=get(v)]; w <- split(seq_len(nrow(x)),x$week)
  f <- function(i) c(coef(lm(ratio~z,x[i]))[2],coef(lm(ratio~z+rh+ref,x[i]))[2]); e <- f(seq_len(nrow(x))); b <- replicate(1000,f(unlist(w[sample(length(w),replace=TRUE)]))); q <- function(k) quantile(b[k,],c(.025,.975)); s1 <- sd(x$z)
  data.table(site=s,version=v,days=nrow(x),R2=cor(x$ratio,x$z)^2,R2_saved=old[site==s&var==v]$R2,p05=quantile(x$z,.05),median=median(x$z),p95=quantile(x$z,.95),slope=e[1],lo=q(1)[1],hi=q(1)[2],per_sd=e[1]*s1,per_sd_lo=q(1)[1]*s1,per_sd_hi=q(1)[2]*s1,elasticity=e[1]*mean(x$z)/mean(x$ratio),el_lo=q(1)[1]*mean(x$z)/mean(x$ratio),el_hi=q(1)[2]*mean(x$z)/mean(x$ratio),slope_adj=e[2],adj_lo=q(2)[1],adj_hi=q(2)[2]) }))))
stopifnot(max(abs(res$R2-res$R2_saved))<1e-8); fwrite(res,file.path(OUT,"mechanism/output/00_predicted_response_slopes.csv")); print(res[,lapply(.SD,function(v) if(is.numeric(v)) round(v,3) else v)])
D <- c(.1,.15,.2,.25,.3,.35,.4,.5,.6,.7,.8); print(data.table(D,Csca=signif(sapply(D,scatter),3),sizing=round(sizing_eff(D),3),detect=round(detect_eff(D),3),resp=round(sapply(D,scatter)*sizing_eff(D)/(pi/6*D^3),2),resp_limit=round(sapply(D,scatter)*sizing_eff(D)*detect_eff(D)/(pi/6*D^3),2)))
cat("volume above/below limits: fraction of sub-0.81 volume below 0.1 um\n")
