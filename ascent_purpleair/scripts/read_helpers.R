# read_helpers.R: checks shared by the scripts that read the ASCENT files. Source it after data.table.
# complete_scans(L, nm): L has one row per bin (i = hour, d = diameter, v = dN/dlogD); nm turns d into nanometres. It keeps the hours that have a value in every
# bin from their first diameter (20 nm or less) up to 798.6 nm, at 128 bins per decade: every value is a finite number, and every diameter is positive and one bin
# above the one before it, so a diameter given twice does not make up for a missing one. An hour with a bin missing, a coarser or doubled grid, or a range that ends
# below 798.6 nm has no particle volume below 0.81 um that can be compared with the others, so it counts as having no size distribution. Without this check the
# missing bins would be read as zero particles. A bin with a measured value of zero is kept as zero.
complete_scans <- function(L,nm=1) {
  a <- L[is.na(d)|d*nm<=798.7,{ x <- sort(d*nm,na.last=TRUE); .(bad=sum(!is.finite(v)),lo=x[1],hi=x[.N],even=all(is.finite(x)&x>0)&&all(abs(diff(log10(x))-1/128)<2e-4)) },by=i]
  a[,short:=!is.na(hi)&hi<798]; a[,ok:=bad==0&!short&even&lo<=20]
  cat("Size distributions read:",nrow(a),"; left out, a bin has no value:",a[bad>0,.N],", range ends below 798.6 nm:",a[bad==0&short,.N],", other grid:",a[bad==0&!short&!ok,.N],"\n")
  L[i%in%a[ok==TRUE,i]] }
# expand_samples(x): one row for each hour that a sample covers (x needs hour = its first hour and sample_time_min). The hours are counted within each record,
# because the same record can be in the files twice and both copies cover the same hours.
expand_samples <- function(x) { x <- copy(x)[,`:=`(rec=.I,nh=pmax(1L,round(sample_time_min/60)))]; x <- x[rep(seq_len(.N),nh)]; x[,hour:=hour+3600*(rowid(rec)-1)]; x[,c("rec","nh"):=NULL][] }
