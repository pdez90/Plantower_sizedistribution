# jpl_size_by_filter.R   Volume above 0.81 and 1 um measured by the JPL GRIMM over each SPARTAN filter day. Feeds crustal_elements.R.
# Run in the Plantower_size folder: Rscript aim1_composition/jpl_size_by_filter.R "inputs/jpl_instruments" aim1_composition/output/jpl_prep
# Uses R_analysis/jpl_bias_analysis.R for loading and definitions; its files go to the folder named above, so nothing in R_analysis changes.
a <- commandArgs(TRUE); stopifnot(length(a)==2,!grepl("R_analysis",a[2])); invisible(capture.output(suppressMessages(source("R_analysis/jpl_bias_analysis.R"))))
cw <- function(lo) per_bin(function(d) if(d>=lo) pi/6*d^3 else 0)
gr[,`:=`(v_all=as.vector(cf%*%cw(0)),v081=as.vector(cf%*%cw(.81)),v1=as.vector(cf%*%cw(1)))]
s <- fread(data_file("FilterBased_ChemSpecPM25_SPARTAN.csv"),skip=1,fill=TRUE); setnames(s,trimws(names(s)))
s[,start:=hour_id(to_seconds(sprintf("%d-%d-%d %d",as.integer(Start_Year_local),as.integer(Start_Month_local),as.integer(Start_Day_local),as.integer(Start_hour_local)),"%Y-%m-%d %H"))]
mass <- s[grepl("PM2.5 mass",Parameter_Name,fixed=TRUE,useBytes=TRUE),.(start,ref=as.numeric(Value))]
out <- mass[,{ k <- gr[hour>=start&hour<start+24&!is.na(g_pm25)]; h <- all_h[hour>=start&hour<start+24]
  if(nrow(k)>=18) .(ref=ref[1],hours=nrow(k),share081=sum(k$v081)/sum(k$v_all),share1=sum(k$v1)/sum(k$v_all),v081=mean(k$v081),g25=mean(k$g_pm25),rh=mean(h$pa_rh,na.rm=TRUE)/100,week=week_id(start),mon=format(hour_date(start),"%Y-%m")) },by=start]
nm <- c(Al="Aluminum",Si="Silicon",Ca="Calcium",Ti="Titanium",Fe="Iron",Zn="Zinc",S="Sulfur"); x <- s[grepl("XRF",Analysis_Description,useBytes=TRUE)]
x <- rbindlist(lapply(names(nm),function(k) x[grepl(paste0(nm[[k]]," "),Parameter_Name,fixed=TRUE,useBytes=TRUE),.(start,el=k,v=as.numeric(Value),mdl=as.numeric(MDL))]))
fwrite(out,file.path(out_dir,"filter_sizes.csv")); fwrite(x,file.path(out_dir,"filter_elements.csv")); cat("filters with sizes",nrow(out),"with elements",uniqueN(x$start),"\n"); print(x[,.N,by=el])
