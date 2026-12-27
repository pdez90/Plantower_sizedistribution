# smps_correction_daily.R
# Daily means of the hourly modeled optical response (original and corrected SMPS diameters), with the same size hours as the paper's matched analysis.
# Input: P_corrected_predictors.csv from the ASCENT bias analysis: site, hour (UTC), observed, corrected, corrected_fig7, corrected_none. Output: output/smps_correction_daily.csv for smps_correction_check.R.
# Run: Rscript smps_correction_daily.R <hourly csv>
HERE1 <- "./aim1_composition"
source(file.path(HERE1,"matched_days.R"))   # gives m (healthy monitors), R (hourly V3), Z, S3
x <- fread(commandArgs(TRUE)[1]); if(!inherits(x$hour,"POSIXct")) x[,hour:=as.POSIXct(hour,tz="UTC",tryFormats=c("%Y-%m-%dT%H:%M:%SZ","%Y-%m-%d %H:%M:%S","%Y-%m-%d %H:%M"))]; stopifnot(!anyDuplicated(x,by=c("site","hour")),!anyNA(x$hour))
vs <- grep("^corrected",names(x),value=TRUE)
h0 <- merge(unique(m[site%in%S3&smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0&!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC")),.(site,hour,day=as.integer(local_std_day))]),R,by=c("site","hour"))
h0 <- merge(h0,Z[,.(site,day)],by=c("site","day")); h <- merge(h0,x,by=c("site","hour"),all.x=TRUE); cat("Size hours on the 533 days:",nrow(h0),"  in the file:",sum(is.finite(h$observed)),"\n")
cat("file 'observed' / my hourly R, range:",signif(range(h$observed/h$V3,na.rm=TRUE),6),"\n"); for(v in vs) cat(v,"missing or not positive on hours where observed exists:",sum(is.finite(h$observed)&!(is.finite(h[[v]])&h[[v]]>0)),"\n")
d <- h[,c(list(hours=.N,R_original=mean(V3)),lapply(.SD,function(v) if(sum(is.finite(v))>=18) mean(v,na.rm=TRUE) else NA_real_)),by=.(site,day),.SDcols=vs]; setnames(d,vs,paste0("R_",vs)); fwrite(d,O("smps_correction_daily.csv")); cat("days written:",nrow(d),"\nDONE\n")
