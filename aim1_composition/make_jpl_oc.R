# make_jpl_oc.R
# Daily organic carbon and organic mass (FT-IR) for the JPL filters, by filter start date, from the SPARTAN file for Pasadena (USPA, reconstructed PM2.5, data version 3.1.4, updated 2026-12-04).
# Keeps 24-hour filters that start at 09:00 on the days used in the paper. No randomness. Replaces make_jpl_oc.py.
# Run: Rscript make_jpl_oc.R      Writes jpl_oc.csv, the input of jpl_organic_check.R. If a jpl_oc.csv is already there, the values must match it.
suppressPackageStartupMessages(library(data.table)); HERE <- "./aim1_composition"
if(!file.exists("aim1_composition/spartan/FilterBased_ReconstrPM25_USPA.csv")) stop("The SPARTAN filter file is not in this repository, because it holds daily values measured at JPL. data_sources/spartan_file.csv says where to get it. Put it in aim1_composition/spartan/")
f <- file.path(HERE,"spartan/FilterBased_ReconstrPM25_USPA.csv"); L <- readLines(f,encoding="UTF-8"); d <- fread(f,skip=grep("Site_Code",L)[1]-1,strip.white=TRUE); setnames(d,trimws(names(d)))
d[,`:=`(P=trimws(Parameter_Name),t0=as.IDate(sprintf("%04d-%02d-%02d",Start_Year_local,Start_Month_local,Start_Day_local)))]
r <- d[Hours_sampled==24&Start_hour_local==9&P%in%c("OM PM2.5","OC PM2.5")]; w <- dcast(r,t0~P,value.var="Value",fun.aggregate=mean); setnames(w,c("OM PM2.5","OC PM2.5"),c("OM","OC"))
u <- fread(file.path(HERE,"jpl_purpleair_filter_composition_days.csv"))[,t0:=as.IDate(t0)]; x <- merge(u[,.(t0,f_OM,tot)],w,by="t0",all.x=TRUE); stopifnot(nrow(x)==148,!anyNA(x$OC),max(abs(x$f_OM*x$tot-pmax(x$OM,0)))<.01)
out <- file.path(HERE,"jpl_oc.csv"); if(file.exists(out)) { o <- fread(out)[,t0:=as.IDate(t0)]; z <- merge(o,x,by="t0",suffixes=c("_old","")); m <- max(abs(z$OM_old-z$OM),abs(z$OC_old-z$OC)); cat("Largest difference from the existing jpl_oc.csv:",m,"on",nrow(z),"days\n"); stopifnot(nrow(z)==148,nrow(o)==148,m<1e-9) }
fwrite(x[,.(t0,OM,OC)],out); cat("jpl_oc.csv written:",nrow(x),"days\nDONE\n")
