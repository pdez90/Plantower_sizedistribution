# matched_days.R   Shared data step: station-days with PurpleAir, reference, weather, composition and size. Gives Z (median of valid monitors), Zn (ASCENT-named monitor), main, m, R, S3, H.
# Also runs composition_transfer.R, which rewrites its own outputs unchanged.
HERE0 <- "./aim1_composition"
invisible(capture.output(source(file.path(HERE0,"composition_transfer.R")))); set.seed(2); B <- 1000
OUTA <- file.path(ROOT,"ascent_purpleair"); H <- new.env(); sys.source(file.path(OUTA,"scripts/size_helpers.R"),H); S3 <- c("Rubidoux","LookRock","SouthDeKalb")
eff_table1 <- function(D) exp(approx(log(c(.01,.30,.40,.70,1,2,10)),log(c(1,1,.724,.340,.135,.047,.010)),log(D),rule=2)$y)
det_fig5 <- function(D) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),D,yleft=0,yright=1)$y

## Hourly predicted response from the SMPS bins, all five sites
s <- as.data.table(arrow::read_parquet(file.path(OUTA,"output/ascent_SMPS_L2.parquet"),col_select=c("site","hour","concentration_json")))[site%in%SITES]
kv <- strsplit(gsub('[{}" ]','',fifelse(is.na(s$concentration_json),"",s$concentration_json)),","); L <- data.table(i=rep(seq_along(kv),lengths(kv)),x=unlist(kv))[grepl(":",x,fixed=TRUE)]
L[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d)/1000,v=suppressWarnings(as.numeric(v)))]; source("./ascent_purpleair/scripts/read_helpers.R"); L <- complete_scans(L,1000)[d<=.7987]
um <- sort(unique(L$d)); cs <- vapply(um,H$scatter,0); w1 <- cs*H$sizing_eff(um); w3 <- cs*eff_table1(um)*det_fig5(um); L[,k:=match(d,um)]
R <- L[,.(vol=sum(v*pi/6*d^3),V1=sum(v*w1[k]),V3=sum(v*w3[k])),by=i][,`:=`(V1=V1/vol,V3=V3/vol)]; R <- cbind(s[R$i,.(site,hour)],R[,.(V1,V3)])
z <- m[smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0&!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC"))]
z <- merge(unique(z[,.(site,hour,day=as.integer(local_std_day),size_pred)],by=c("site","hour")),R,by=c("site","hour")); stopifnot(z[,max(abs(V1/size_pred-1))]<1e-6)
z <- z[,.(hz=.N,V1=log(mean(V1)),V3=log(mean(V3))),by=.(site,day)][hz>=18]
join <- function(D) merge(D,z,by=c("site","day"))[,`:=`(lr=lp-ly,mon=format(as.Date(day,origin="1970-01-01"),"%Y-%m"),bcs=bc/(nr+bc))][]
Z <- join(main); Zn <- join(daily(m[pa_ascent_named==TRUE],"pa_rh","pa_temp_c"))
cnt <- function(D) D[,.(days=.N,weeks=uniqueN(week),months=uniqueN(mon),first=as.Date(min(day)),last=as.Date(max(day))),by=site]
cat("\n== Days, weeks and months per site after matching PurpleAir, reference, weather, ACSM and size\nHealthy sensors at the station (main)\n"); print(cnt(Z)); cat("ASCENT-named sensor only\n"); print(cnt(Zn))
cat("Composition days before matching to size\n"); print(cnt(copy(main)[,mon:=format(as.Date(day,origin="1970-01-01"),"%Y-%m")]))
cat("\nOverlap of the two predictors: R2 of log size response on sulfate and nitrate shares, within site\n"); print(Z[site%in%S3,.(R2_V3=round(summary(lm(V3~s_so4+s_no3))$r.squared,2),R2_V1=round(summary(lm(V1~s_so4+s_no3))$r.squared,2),sd_log_ratio=round(sd(lr),2)),by=site])

