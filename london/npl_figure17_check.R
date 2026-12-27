# Monthly means of the UK-AIR aerosol columns against values read by eye from Figures 17 and 18 of NPL Report ENV 43 (2021 network report).
# Reading error is about 0.05 ug/m3. Run after step 2:  Rscript npl_figure17_check.R
suppressMessages(library(data.table)); u<-fread(cmd="gzip -dc uk_air_hourly.csv.gz",colClasses="character")
n<-function(v){b<-startsWith(v,"<"); x<-suppressWarnings(as.numeric(sub("<","",v))); fifelse(b,x/2,x)}
u[,month:=paste0(substr(date,7,10),"-",substr(date,4,5))]; m<-u[,.(org=mean(n(org),na.rm=TRUE),so4=mean(n(so4),na.rm=TRUE),no3=mean(n(no3),na.rm=TRUE)),by=month]
f<-data.table(month=c(sprintf("2020-%02d",4:12),sprintf("2021-%02d",1:12)),
  npl_org=c(6.53,4.36,4.38,2.82,6.63,4.6,NA,4.68,2.65,2.36,1.83,4.13,2.53,2.28,3.32,3.30,2.10,3.93,2.32,3.47,2.53),
  npl_so4=c(1.10,NA,NA,NA,1.12,NA,NA,NA,NA,.35,.29,.61,.68,.90,1.45,1.45,.80,1.12,.56,.49,NA),
  npl_no3=c(4.60,NA,NA,NA,2.05,NA,NA,NA,NA,.95,.88,.79,1.26,NA,NA,NA,NA,NA,NA,NA,NA))
o<-merge(m,f,by="month"); for(v in c("org","so4","no3")) set(o,j=paste0("ratio_",v),value=o[[v]]/o[[paste0("npl_",v)]])
print(o[,lapply(.SD,function(x) if(is.numeric(x)) round(x,2) else x)]); fwrite(o,"npl_figure17_check.csv")
