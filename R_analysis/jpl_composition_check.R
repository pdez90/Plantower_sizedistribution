# Checks how the SPARTAN composition used for the JPL calibration was built. Descriptive counts only. Run from the project files folder.
library(data.table)
if(!file.exists("aim1_composition/spartan/FilterBased_ReconstrPM25_USPA.csv")) stop("The SPARTAN filter file is not in this repository, because it holds daily values measured at JPL. data_sources/spartan_file.csv says where to get it. Put it in aim1_composition/spartan/")
f<-"aim1_composition/spartan/FilterBased_ReconstrPM25_USPA.csv"
d<-fread(f,skip="Site_Code",fill=TRUE);d[,t0:=as.Date(sprintf("%d-%d-%d",Start_Year_local,Start_Month_local,Start_Day_local))]
e<-fread("aim1_composition/jpl_purpleair_filter_composition_days.csv")[pa>=1&M>=1];e[,t0:=as.Date(t0)]
x<-d[t0%in%e$t0&Hours_sampled==24&Start_hour_local==9]
print(x[,.(n=.N,days=uniqueN(t0),neg=sum(Value<=0,na.rm=T),dup=sum(duplicated(t0))),by=.(Parameter_Name,Method_Code)])
w<-dcast(x,t0~Parameter_Name,value.var="Value",fun.aggregate=mean)
m<-merge(e,w,by="t0");cat("n",nrow(m),"max |OM diff|",max(abs(m$f_OM*m$tot-pmax(m$`OM PM2.5`,0))),"\n")
m[,`:=`(sum=`OM PM2.5`+`Sulfate Ion PM2.5`+`Nitrate Ion PM2.5`)]
q<-function(x)round(quantile(x,c(.05,.25,.5,.75,.95),na.rm=T),3)
print(list(OMOC=q(m$`OM PM2.5`/m$`OC PM2.5`),no3=q(m$no3/(m$f_OM+m$so4+m$no3)),so4=q(m$so4/(m$f_OM+m$so4+m$no3)),nr_of_mass=q(m$sum/m$M),s_no3_gt=mean(m$no3/(m$f_OM+m$so4+m$no3)>.2)))
print(m[,.(n=.N,no3=median(no3/(f_OM+so4+no3))),by=.(q=quarter(t0))][order(q)])
print(x[Parameter_Name%in%c("OM PM2.5","Nitrate Ion PM2.5"),.N,by=.(Parameter_Name,Flag)])
c<-fread("inputs/jpl_instruments/FilterBased_ChemSpecPM25_SPARTAN.csv",skip="Site_Code",fill=TRUE);print(names(c))
cat("\nOM<OC:",sum(m$`OM PM2.5`<m$`OC PM2.5`)," OM<1.4OC:",sum(m$`OM PM2.5`<1.4*m$`OC PM2.5`)," r",cor(m$`OM PM2.5`,m$`OC PM2.5`)," rs",cor(m$`OM PM2.5`,m$`OC PM2.5`,method="spearman"),"\n")
print(rbind(OM=q(m$`OM PM2.5`),OC=q(m$`OC PM2.5`),mass=q(m$M)))
print(m[,.(n=.N,OM=median(`OM PM2.5`),OC=median(`OC PM2.5`),r=median(`OM PM2.5`/`OC PM2.5`)),by=.(ym=format(t0,"%Y-%m"))])
for(k in c(1.4,1.8)){o<-k*m$`OC PM2.5`;t<-o+m$`Sulfate Ion PM2.5`+m$`Nitrate Ion PM2.5`;cat(k,"no3",q(m$`Nitrate Ion PM2.5`/t),"| so4",q(m$`Sulfate Ion PM2.5`/t),"| r with used no3",cor(m$`Nitrate Ion PM2.5`/t,m$no3/(m$f_OM+m$so4+m$no3))," so4",cor(m$`Sulfate Ion PM2.5`/t,m$so4/(m$f_OM+m$so4+m$no3)),"| sum/mass",q(t/m$M),"\n")}
a<-dcast(d[Parameter_Name%in%c("OM PM2.5","OC PM2.5")],Filter_ID+t0~Parameter_Name,value.var="Value");cat("all filters OM<OC",a[!is.na(`OM PM2.5`)&!is.na(`OC PM2.5`),paste(sum(`OM PM2.5`<`OC PM2.5`),"of",.N)],"\n")
print(c[Parameter_Name%like%"OM|OC",.(.N,mdl=median(MDL,na.rm=T),unc=median(UNC,na.rm=T)),by=Parameter_Name])
