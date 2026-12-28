# size_response_versions.R   Repeats section D of followup_checks.R (does the predicted size response help at a left-out site?)
# with four versions of the predicted response. Main version is V3, chosen because it is closest to Figure 5 of Ouimette et al. (2024), not by its result.
# V1 (used in followup_checks.R) had been seen before this was written. Same days and same models as there; only the response changes.
# Run: Rscript size_response_versions.R     ascent_purpleair is only read.
HERE0 <- "./aim1_composition"
invisible(capture.output(source(file.path(HERE0,"composition_transfer.R"))))
OUTA <- file.path(ROOT,"ascent_purpleair"); H <- new.env(); sys.source(file.path(OUTA,"scripts/size_helpers.R"),H)
S3 <- c("Rubidoux","LookRock","SouthDeKalb"); b0 <- F[[BASE]]

## Sizing efficiency and roll-off, as in ascent_purpleair/mechanism/scripts/mech_helpers.R
eff_table1 <- function(D) exp(approx(log(c(.01,.30,.40,.70,1,2,10)),log(c(1,1,.724,.340,.135,.047,.010)),log(D),rule=2)$y)
det_fig5 <- function(D) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),D,yleft=0,yright=1)$y
RF <- list(V1=function(D) H$sizing_eff(D),V2=function(D) H$sizing_eff(D)*det_fig5(D),V3=function(D) eff_table1(D)*det_fig5(D),V4=function(D) H$sizing_eff(D)*H$detect_eff(D))
LV <- c(V1="V1 Eq. 16, no roll-off (first reported)",V2="V2 Eq. 16, Figure 5 roll-off",V3="V3 Table 1, Figure 5 roll-off (MAIN)",V4="V4 Eq. 16, Figure 7 detection limit")

## Hourly response per unit volume from the SMPS bins
s <- as.data.table(arrow::read_parquet(file.path(OUTA,"output/ascent_SMPS_L2.parquet"),col_select=c("site","hour","concentration_json")))[site%in%S3]
kv <- strsplit(gsub('[{}" ]','',fifelse(is.na(s$concentration_json),"",s$concentration_json)),","); L <- data.table(i=rep(seq_along(kv),lengths(kv)),x=unlist(kv))[grepl(":",x,fixed=TRUE)]
L[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d)/1000,v=suppressWarnings(as.numeric(v)))]; source("./ascent_purpleair/scripts/read_helpers.R"); L <- complete_scans(L,1000)[d<=.7987]
um <- sort(unique(L$d)); cs <- vapply(um,H$scatter,0); L[,`:=`(k=match(d,um),vol=v*pi/6*d^3)]
for(v in names(RF)) set(L,j=v,value=L$v*(cs*RF[[v]](um))[L$k])
R4 <- L[,c(list(vol=sum(vol)),lapply(.SD,sum)),by=i,.SDcols=names(RF)]; for(v in names(RF)) set(R4,j=v,value=R4[[v]]/R4$vol)
R4 <- cbind(s[R4$i,.(site,hour)],R4[,names(RF),with=FALSE])

## Same hours and days as before
z <- m[smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0&!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC"))&site%in%S3]
z <- merge(unique(z[,.(site,hour,day=as.integer(local_std_day),size_pred)],by=c("site","hour")),R4,by=c("site","hour"))
cat("Largest relative difference between V1 here and size_pred in the merged file:",z[,max(abs(V1/size_pred-1))],"\n"); stopifnot(z[,max(abs(V1/size_pred-1))]<1e-6)
z <- z[,c(list(hz=.N),lapply(.SD,function(x) log(mean(x)))),by=.(site,day),.SDcols=names(RF)][hz>=18]
Z <- merge(main,z,by=c("site","day")); stopifnot(!anyNA(Z[,names(RF),with=FALSE]))
cat("\nDays and spread of log response\n"); print(Z[,c(list(days=.N,weeks=uniqueN(week)),lapply(.SD,function(x) round(sd(x),3))),by=site,.SDcols=names(RF)])
stopifnot(identical(Z[,.N,by=site][match(S3,site),N],c(161L,159L,213L)))   # same days as followup_checks.R

run <- function(Z,sites,lab) { F0 <- F; F <<- c(F0[1:2],setNames(paste0(b0,"+",names(RF)),LV)); on.exit(F <<- F0); P <- loso(Z,sites); k <- c("EPA correction",names(F))
  cat("\n==",lab,": MAE at the site left out\n"); t <- sc(P,k); print(r2(dcast(t,factor(model,k)~site,value.var="MAE")[,Mean:=rowMeans(.SD),.SDcols=sites]))
  g <- rbindlist(lapply(LV,function(v) gain(P,BASE,v,sites))); cat("Reduction in MAE (positive = size response helps)\n"); g[,cell:=sprintf("%.3f (%.3f, %.3f)",cut,lo,hi)]; print(dcast(g,comparison~factor(site,c(sites,"Mean of sites")),value.var="cell")); list(t[,set:=lab],g[,set:=lab]) }
a <- run(Z,S3,"Three sites"); fwrite(a[[1]],O("size_versions_scores.csv")); fwrite(a[[2]],O("size_versions_gain.csv"))

cat("\n== Coefficient of log response within each site, after PurpleAir, RH and temperature (negative = correction goes the expected way; weekly-clustered SE)\n")
print(r2(rbindlist(lapply(names(RF),function(v) rbindlist(lapply(S3,function(st) { d <- Z[site==st]; f <- lm(as.formula(paste("ly~",b0,"+",v)),d); X <- model.matrix(f); u <- rowsum(X*resid(f),d$week); B <- solve(crossprod(X)); V <- B%*%crossprod(u)%*%B; data.table(version=v,site=st,est=coef(f)[[v]],se=sqrt(diag(V))[[v]]) }))))))
cat("\nDONE\n")
