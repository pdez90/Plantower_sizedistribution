# 10_size_plausibility.R: is SMPS volume physically consistent with reference PM2.5 and ACSM mass, month by month?
library(data.table);source("./ascent_purpleair/scripts/stations.R");options(width=200)
m<-unique(as.data.table(arrow::read_parquet(file.path(OUT,"output/merged_hourly.parquet")))[smps_qc==1],by=c("site","hour"))
m[,acsm:=acsm_organics_STP_ug_m3+acsm_sulfate_STP_ug_m3+acsm_nitrate_STP_ug_m3+acsm_ammonium_STP_ug_m3][acsm_qc!=1,acsm:=NA]
r<-m[ref_pm25>=1,.(n=.N,N=round(median(smps_number_cm3)),mass15=round(median(1.5*size_vol_lt081),1),ref=round(median(ref_pm25),1),mass_over_ref=round(median(1.5*size_vol_lt081/ref_pm25),2),mass_over_acsm=round(median(1.5*size_vol_lt081*smps_stp_factor/acsm,na.rm=T),2),r_ref=round(cor(size_vol_lt081,ref_pm25,method="spearman"),2),smd=round(median(size_smd_010_081)),mmd=round(median(size_mmd_lt081))),by=.(site,month=format(hour,"%Y-%m",tz="UTC"))]
print(r[order(site,month)],nrows=100)
