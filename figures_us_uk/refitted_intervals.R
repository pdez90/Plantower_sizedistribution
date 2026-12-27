# refitted_intervals.R
# One table of the M1 to M4 results at the UK sites and the three ASCENT stations: bias R2, calibration MAE and their changes from M1.
# In every interval, weeks were resampled and all models refitted. No calculation here: the values come from the result tables of each analysis.
# Run in this folder, after the comp2 and london stages: Rscript refitted_intervals.R <main folder> <london folder>. Writes refitted_intervals_bias_calibration.csv
suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE); root <- if(length(a)>=1) a[1] else ".."; lon <- if(length(a)>=2) a[2] else "../london"
u <- fread(file.path(lon,"london_composition_models.csv"))[case%in%c("London, main","Manchester, same terms")][,site:=sub(",.*","",case)]; stopifnot(nrow(u)==8)
v <- fread(file.path(root,"aim1_composition/output/nested_refitted_intervals.csv"))
days <- c(Rubidoux=161,LookRock=159,SouthDeKalb=213,Mean=533); lab <- c(Rubidoux="ASCENT, Rubidoux",LookRock="ASCENT, LookRock",SouthDeKalb="ASCENT, SouthDeKalb",Mean="ASCENT, mean of three stations")
uk <- rbind(u[,.(site,days,what="MAE",model,est=MAE,lo=NA_real_,hi=NA_real_)],u[,.(site,days,what="R2_bias",model,est=R2_bias,lo=NA_real_,hi=NA_real_)],
  u[,.(site,days,what="MAE_change_from_M1",model,est=dMAE,lo=dMAE_lo,hi=dMAE_hi)],u[,.(site,days,what="R2_bias_change_from_M1",model,est=dR2,lo=dR2_lo,hi=dR2_hi)])
nm <- c(MAE="MAE",R2="R2_bias"); us <- rbind(v[,.(site=lab[site],days=days[site],what=nm[measure],model,est=value,lo=value_lo,hi=value_hi)],v[,.(site=lab[site],days=days[site],what=paste0(nm[measure],"_change_from_M1"),model,est=change_from_M1,lo=change_lo,hi=change_hi)])
R <- rbind(uk,us)[order(match(site,c("London","Manchester",lab)),match(what,c("MAE","R2_bias","MAE_change_from_M1","R2_bias_change_from_M1")),model)]; stopifnot(nrow(R)==96); R[,resamples:=2000L]
for(k in c("est","lo","hi")) set(R,j=k,value=round(R[[k]],4)); fwrite(R,"refitted_intervals_bias_calibration.csv"); print(R[what%like%"change"&model=="M4"])
