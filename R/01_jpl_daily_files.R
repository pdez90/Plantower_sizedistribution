# 01_jpl_daily_files.R
# Makes the two JPL input files that were first made outside R (the first by an unrecorded step, the second in Python, composition_check.py):
#   aim1_composition/jpl_daily_purpleair_met.csv                  one row per 09:00 to 09:00 PST day: PurpleAir, weather, GRIMM
#   aim1_composition/jpl_purpleair_filter_composition_days.csv    the days with a SPARTAN filter and full composition
# No random numbers. Run from the pipeline folder: Rscript R/01_jpl_daily_files.R
# The rules of the first file were not written down. They were worked out by matching the existing file (see README, "What was rebuilt").
suppressPackageStartupMessages(library(data.table)); invisible(Sys.setlocale("LC_TIME","C"))
B <- "inputs/jpl_instruments"; H <- "aim1_composition"
sec <- function(x,k) as.numeric(as.POSIXct(x,format=k,tz="Etc/GMT+8"))          # all JPL times are PST, no daylight saving
day9 <- function(hour) floor((hour-17)/24)                                       # hour = hours since 1970 UTC; a day runs 09:00 to 09:00 PST and is named by its first date
av <- function(x) mean(x,na.rm=TRUE)

## PurpleAir: readings with both channels, hours with 23 or more of 30 readings that pass the channel rule, then the mean of hours
p <- fread(file.path(B,"PurpleAir PA-II_2-min.csv")); setnames(p,1,"time"); p[,s:=sec(time,"%m/%d/%Y %I:%M:%S %p")]
p <- unique(p[!is.na(s)&!is.na(pm2.5_cf_1_a)&!is.na(pm2.5_cf_1_b)],by="s")
cnt <- function(k) rowMeans(cbind(p[[paste0(k,"_um_count_a")]],p[[paste0(k,"_um_count_b")]]),na.rm=TRUE)
q <- p[,.(hour=floor(s/3600),a=pm2.5_cf_1_a,b=pm2.5_cf_1_b,pa=(pm2.5_cf_1_a+pm2.5_cf_1_b)/2,pa_rh=humidity,pa_tF=temperature)]; for(k in c("0.3","0.5","1.0","2.5")) q[,(paste0("c",k)):=cnt(k)]
h <- q[,c(lapply(.SD,av),list(n=.N)),by=hour][n>=23]; h <- h[!((abs(a-b)>5&abs(a-b)/((a+b)/2)>.61)%in%TRUE)]
v <- c("pa","pa_rh","pa_tF","c0.3","c0.5","c1.0","c2.5"); d <- h[,c(lapply(.SD,av),list(n_pa=.N)),by=.(day=day9(hour)),.SDcols=v]

## Weather station, 15 minutes: hourly means (rain: hourly total), then the mean of hours
w <- fread(file.path(B,"Davis Vantage Pro2 Weather Station_15-min.csv")); nm <- names(w); cl <- function(x) { i <- which(startsWith(nm,x)); stopifnot(length(i)==1); suppressWarnings(as.numeric(w[[i]])) }
w <- data.table(hour=floor(sec(w[[1]],"%m/%d/%Y %I:%M %p")/3600),tF=cl("Temp - "),rh=cl("Hum - "),ws=cl("Avg Wind Speed"),rain=cl("Rain - "))[!is.na(hour)]
w <- w[,.(rh=av(rh),tF=av(tF),ws=av(ws),rain=sum(rain,na.rm=TRUE)),by=hour][is.finite(rh)]; w <- w[,.(rh=mean(rh),tF=av(tF),ws=av(ws),rain=mean(rain),n_rh=.N),by=.(day=day9(hour))]

## GRIMM, hourly
g <- fread(file.path(B,"GRIMM EDM164_1-hr_Nov2021-May2023.csv")); setnames(g,1:4,c("time","g10","g25","g1")); g[,hour:=floor(sec(time,"%m/%d/%Y %I:%M %p")/3600)]
g <- g[!is.na(g25),.(grimm25=mean(g25),grimm1=av(g1),grimm10=av(g10),n_grimm=.N),by=.(day=day9(hour))]

d <- merge(merge(d,w,by="day",all.x=TRUE),g,by="day",all.x=TRUE); for(k in c("n_rh","n_grimm")) d[is.na(get(k)),(k):=0L]
d[,day:=as.IDate(as.Date(day,origin="1970-01-01"))]; setorder(d,day); setcolorder(d,c("day",v,"rh","tF","ws","rain","grimm25","grimm1","grimm10","n_pa","n_rh","n_grimm")); fwrite(d,file.path(H,"jpl_daily_purpleair_met.csv")); cat("jpl_daily_purpleair_met.csv:",nrow(d),"days\n")

## SPARTAN filters (USPA, reconstructed PM2.5): 24-hour filters that start at 09:00, joined by start date
if(!file.exists("aim1_composition/spartan/FilterBased_ReconstrPM25_USPA.csv")) stop("The SPARTAN filter file is not in this repository, because it holds daily values measured at JPL. data_sources/spartan_file.csv says where to get it. Put it in aim1_composition/spartan/")
f <- file.path(H,"spartan/FilterBased_ReconstrPM25_USPA.csv"); r <- fread(f,skip=grep("Site_Code",readLines(f,encoding="UTF-8"))[1]-1,strip.white=TRUE); setnames(r,trimws(names(r)))
r[,`:=`(P=trimws(Parameter_Name),t0=as.IDate(sprintf("%04d-%02d-%02d",Start_Year_local,Start_Month_local,Start_Day_local)))]
r <- dcast(r[Hours_sampled==24&Start_hour_local==9],t0~P,value.var="Value",fun.aggregate=mean,na.rm=TRUE)
setnames(r,c("Filter PM2.5 mass","Sulfate Ion PM2.5","Nitrate Ion PM2.5","Ammonium Ion PM2.5","BC PM2.5","OM PM2.5","Fine Soil","Sea Salt"),c("M","SO4","NO3","NH4","BC","OM","soil","salt"))
x <- merge(r,d,by.x="t0",by.y="day"); x <- x[n_pa>=18&M>0]; sp <- c("SO4","NO3","NH4","BC","OM","soil","salt"); x <- x[complete.cases(x[,c(sp,"rh","tF"),with=FALSE])]
for(k in sp) x[get(k)<0,(k):=0]; x[,tot:=SO4+NO3+NH4+BC+OM+soil+salt]
o <- x[,.(t0,pa,M,rh,tF,coarse=fifelse(n_grimm>=18,1-grimm1/grimm25,NA_real_),f_soil=soil/tot,f_OM=OM/tot,so4=SO4/tot,no3=NO3/tot,f_BC=BC/tot,tot)]
for(k in names(o)[-1]) set(o,j=k,value=round(o[[k]],4)); fwrite(o,file.path(H,"jpl_purpleair_filter_composition_days.csv")); cat("jpl_purpleair_filter_composition_days.csv:",nrow(o),"days\n")
