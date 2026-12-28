# figure1_sites.R
# (1) counts of PurpleAir monitors, hours and days at every filter of composition_transfer.R and connect_size_composition.R
# (2) an early US version of Figure 1: map, daily PurpleAir/reference ratio, composition, particle volume distributions
# No model is fitted. Run: Rscript figure1_sites.R     ascent_purpleair is only read; output goes to aim1_composition/output/figure1.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)}); options(width=200)
ROOT <- "."; HERE <- file.path(ROOT,"aim1_composition"); FO <- file.path(HERE,"output/figure1"); dir.create(FO,FALSE,TRUE)
IN <- function(f) file.path(ROOT,"ascent_purpleair/output",f)
SITES <- c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville"); S3 <- SITES[1:3]
LAB <- c(Rubidoux="Rubidoux, CA",LookRock="Look Rock, TN",SouthDeKalb="South DeKalb, GA",QueensCollege="Queens College, NY",Lawrenceville="Lawrenceville, PA")
z0 <- as.POSIXct("2024-07-18",tz="UTC"); z1 <- as.POSIXct("2024-07-31",tz="UTC")
D <- fread(file.path(HERE,"output/daily_input.csv")); Z <- fread(file.path(HERE,"output/connect_days.csv"))

## ---- 1. Counts. Same rules, in the same order, as the two analysis scripts
m <- as.data.table(arrow::read_parquet(IN("merged_hourly.parquet"),col_select=c("site","station","hour","local_std_day","pa_name","pa_dist_m","pa_ascent_named","pa_n_readings","pa_cf1_a","pa_cf1_b","pa_ab_fail","pa_rh","pa_temp_c","ref_pm25","acsm_qc","acsm_organics_STP_ug_m3","acsm_sulfate_STP_ug_m3","acsm_nitrate_STP_ug_m3","smps_qc","smps_month_plausible","size_pred")))[site%in%SITES]
m[,`:=`(pa=(pa_cf1_a+pa_cf1_b)/2,day=as.integer(local_std_day))]
m[,ok:=pa_n_readings>=23&!is.na(pa)]
mon <- m[,.(name=pa_name[1],metres=pa_dist_m[1],ascent_named=pa_ascent_named[1],first=as.Date(min(hour)),last=as.Date(max(hour)),hours=.N,hours_ge23_both_channels=sum(ok),channel_fail_pct=round(100*mean((pa_ab_fail%in%TRUE)[ok]),1)),by=.(site,station)]
mon[,used:=channel_fail_pct<=10]; h0 <- m[ok==TRUE,.(f=mean(pa_ab_fail%in%TRUE)),by=.(site,station)]; mon[h0,used:=i.f<=.10,on=.(site,station)][is.na(used),used:=FALSE]
mon[,reason:=fcase(used,"used",hours_ge23_both_channels==0,"no complete hours",default="channels disagree in >10% of hours")]
fwrite(mon[order(factor(site,SITES),metres,station)],file.path(FO,"monitor_table.csv"))
cat("\nMonitors\n"); print(mon[order(factor(site,SITES),metres)],nrows=60)
u <- uniqueN; sh <- function(d) unique(d[,.(site,hour)])[,.N,by=site]
a0 <- m; a1 <- a0[ok==TRUE]; a2 <- a1[!(pa_ab_fail%in%TRUE)]; a3 <- a2[mon[used==TRUE,.(site,station)],on=.(site,station),nomatch=0]
g <- a3$acsm_qc%in%1; a3[,comp:=g&!is.na(acsm_organics_STP_ug_m3)&!is.na(acsm_sulfate_STP_ug_m3)&!is.na(acsm_nitrate_STP_ug_m3)]
h <- a3[,.(pa=median(pa),nmon=.N,rh=median(pa_rh,na.rm=TRUE),tc=median(pa_temp_c,na.rm=TRUE),ref=ref_pm25[1],comp=comp[1],size=any(smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0),org=fifelse(comp[1],acsm_organics_STP_ug_m3[1],NA_real_),so4=fifelse(comp[1],acsm_sulfate_STP_ug_m3[1],NA_real_),no3=fifelse(comp[1],acsm_nitrate_STP_ug_m3[1],NA_real_)),by=.(site,hour,day)]
h[,size:=size&!(site=="Rubidoux"&hour>=z0&hour<z1)]
r1 <- !is.na(h$ref); r2 <- r1&is.finite(h$rh)&is.finite(h$tc)
H <- rbindlist(list(
 a0[,.(step="1 monitor-hours in the merged file (already 23+ readings), 1 Dec 2022 to 31 Dec 2024",N=.N),by=site],
 a1[,.(step="2 monitor-hours, 23+ readings and both channels",N=.N),by=site],
 a2[,.(step="3 monitor-hours, channels agree",N=.N),by=site],
 a3[,.(step="4 monitor-hours, monitors with >10% disagreement removed",N=.N),by=site],
 sh(a0)[,.(site,step="5 station-hours with any monitor",N)],
 h[,.(step="6 station-hours with a valid monitor",N=.N),by=site],
 h[r1,.(step="7 plus reference PM2.5",N=.N),by=site],
 h[r2,.(step="8 plus monitor humidity and temperature",N=.N),by=site],
 h[r2&comp,.(step="9 plus composition",N=.N),by=site],
 h[r2&comp&size,.(step="10 plus size distribution",N=.N),by=site]))
q <- h[r2,.(hours=.N,hc=sum(comp),pa=mean(pa),ref=mean(ref),nr=sum(pmax(c(mean(org,na.rm=TRUE),mean(so4,na.rm=TRUE),mean(no3,na.rm=TRUE)),0))),by=.(site,day)]; s <- h[size==TRUE,.(hz=.N),by=.(site,day)]; q <- merge(q,s,by=c("site","day"),all.x=TRUE); q[is.na(hz),hz:=0]
k1 <- q$hours>=18; k2 <- k1&q$hc>=18; k3 <- k2&q$pa>=1&q$ref>=1; k4 <- k3&q$nr>.2; k5 <- k4&q$hz>=18
Q <- rbindlist(list(q[k1,.(step="A days, 18+ hours of monitor, reference and weather",N=.N),by=site],q[k2,.(step="B plus 18+ hours of composition",N=.N),by=site],q[k2&pa<1,.(step="  removed: monitor mean <1 ug/m3",N=.N),by=site],q[k2&ref<1,.(step="  removed: reference mean <1 ug/m3",N=.N),by=site],q[k2&(pa<1|ref<1),.(step="  removed: either <1 ug/m3",N=.N),by=site],
 q[k3,.(step="C both means 1+ ug/m3",N=.N),by=site],q[k3&!(nr>.2),.(step="  removed: species sum <=0.2 ug/m3",N=.N),by=site],q[k4,.(step="D five-station transfer days",N=.N),by=site],q[k5,.(step="E also 18+ hours of size",N=.N),by=site]))
T <- rbind(H,Q); T[,step:=factor(step,unique(step))]; W <- dcast(T,step~factor(site,SITES),value.var="N",fill=0); fwrite(W,file.path(FO,"count_table.csv")); cat("\nCounts\n"); print(W)
stopifnot(all.equal(q[k4,.N,by=site][order(site)]$N,D[,.N,by=site][order(site)]$N),all.equal(q[k5&site%in%S3,.N,by=site][order(site)]$N,Z[,.N,by=site][order(site)]$N))
cat("\nCheck against saved analysis inputs: daily ratio max difference",max(abs(merge(q[k4],D,by=c("site","day"))[,pa.x/ref.x-pa.y/ref.y])),"\n")
d4 <- q[k4,.(site,day)]; n1 <- merge(h[r2],d4,by=c("site","day")); fwrite(n1[,.(median=as.numeric(median(nmon)),min=min(nmon),max=max(nmon)),by=site],file.path(HERE,"output/monitors_per_hour.csv")); cat("\nMonitors contributing per station-hour, transfer days\n"); print(n1[,.(median=as.numeric(median(nmon)),min=min(nmon),max=max(nmon),one_monitor_pct=round(100*mean(nmon==1))),by=site])
dz <- q[k5,.(site,day)]; n2 <- merge(h[r2],dz,by=c("site","day")); cat("Same, days with size\n"); print(n2[,.(median=as.numeric(median(nmon)),min=min(nmon),max=max(nmon),one_monitor_pct=round(100*mean(nmon==1))),by=site])
cat("\nDates\n"); print(D[,.(days=.N,first=as.Date(min(day),origin="1970-01-01"),last=as.Date(max(day),origin="1970-01-01")),by=site]); print(Z[,.(days=.N,first=as.Date(min(day),origin="1970-01-01"),last=as.Date(max(day),origin="1970-01-01")),by=site])

## ---- 2. Figure
COL <- c(Rubidoux="#D55E00",LookRock="#009E73",SouthDeKalb="#0072B2"); INK <- "#6B6B6B"
th <- theme_classic(base_size=9)+theme(axis.text=element_text(size=8,colour="black"),axis.title=element_text(size=9),legend.text=element_text(size=8),legend.title=element_blank(),legend.key.size=unit(10,"pt"),plot.tag=element_text(face="bold",size=10),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35))
# A. Albers equal-area conic, standard parallels 29.5 and 45.5 N, centre 96 W, 37.5 N (sphere), km
alb <- function(lon,lat) { r <- pi/180; p1 <- 29.5*r; p2 <- 45.5*r; n <- (sin(p1)+sin(p2))/2; C <- cos(p1)^2+2*n*sin(p1); f <- function(a) 6371*sqrt(C-2*n*sin(a*r))/n; th <- n*(lon+96)*r; list(x=f(lat)*sin(th),y=f(37.5)-f(lat)*cos(th)) }
st <- fread(file.path(HERE,"us_state_outlines.csv")); st[,c("x","y"):=alb(lon,lat)]
P <- fread(IN("ascent_site_coordinates.csv"))[site%in%c(SITES,"LaCasa"),.(site,lon=mlon,lat=mlat)]
P <- rbind(P,data.table(site="JPL",lon=-118.17,lat=34.20)); P[,c("x","y"):=alb(lon,lat)]
P[,role:=factor(fcase(site%in%S3,"Main comparison and transfer test",site%in%c("QueensCollege","Lawrenceville"),"Transfer test",site=="LaCasa","Size-response checks",default="Independent site"),c("Main comparison and transfer test","Transfer test","Size-response checks","Independent site"))]
LB <- data.table(site=c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville","LaCasa","JPL"),t=c("Rubidoux","Look Rock","South DeKalb","Queens\nCollege","Lawrenceville","La Casa","JPL"),dx=c(90,-110,110,110,-110,110,-100),dy=c(-80,40,-70,-130,50,0,60),hj=c(0,1,0,0,1,0,1)); P <- merge(P,LB,by="site")
A <- ggplot()+geom_polygon(data=st,aes(x,y,group=group),fill="grey95",colour="grey75",linewidth=.2)+geom_point(data=P,aes(x,y,shape=role,fill=role),size=1.9,stroke=.6)+geom_text(data=P,aes(x+dx,y+dy,label=t,hjust=hj),size=8/.pt,lineheight=.85)+
 scale_shape_manual(values=c(21,21,24,22))+scale_fill_manual(values=c("black","white","grey70","white"))+coord_equal(clip="off")+theme_void(base_size=9)+theme(legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=8),legend.key.size=unit(10,"pt"),legend.margin=margin(0,0,0,0),plot.tag=element_text(face="bold",size=10))+guides(shape=guide_legend(nrow=2,byrow=TRUE),fill=guide_legend(nrow=2,byrow=TRUE))
# B
D[,ratio:=pa/ref]; o <- D[,.(q05=quantile(ratio,.05),q25=quantile(ratio,.25),q50=median(ratio),q75=quantile(ratio,.75),q95=quantile(ratio,.95),n=.N,low=mean(ratio<1)),by=site][order(q50)]; lv <- o$site; o[,y:=match(site,lv)]; cat("\nPanel B\n"); print(o)
cat("Same on the 533 matched days\n"); print(Z[,.(q05=quantile(pa/ref,.05),q50=median(pa/ref),q95=quantile(pa/ref,.95),n=.N),by=site])
B <- ggplot(o)+geom_vline(xintercept=1,linewidth=.4,linetype=2,colour="grey40")+geom_segment(aes(x=q05,xend=q95,y=y,yend=y),linewidth=.5)+geom_rect(aes(xmin=q25,xmax=q75,ymin=y-.28,ymax=y+.28),fill="grey85",colour="black",linewidth=.4)+geom_segment(aes(x=q50,xend=q50,y=y-.28,yend=y+.28),linewidth=1)+
 scale_x_log10(breaks=c(.5,1,2,4),labels=c("0.5","1","2","4"),expand=expansion(mult=.06))+scale_y_continuous(breaks=o$y,labels=sprintf("%s\n(%d days)",sub(",.*","",LAB[o$site]),o$n))+labs(x=expression("Daily PurpleAir/reference "*PM[2.5]),y=NULL)+th
# C
S <- melt(D[,.(Organics=mean(1-s_so4-s_no3),Sulfate=mean(s_so4),Nitrate=mean(s_no3)),by=site],id.vars="site"); cat("\nPanel C\n"); print(dcast(S,site~variable)[,lapply(.SD,function(v) if(is.numeric(v)) round(v,3) else v)])
S[,y:=match(site,lv)]; S[,variable:=factor(variable,c("Nitrate","Sulfate","Organics"))]; setorder(S,site,-variable); S[,mid:=100*(cumsum(value)-value/2),by=site]
C <- ggplot(S,aes(100*value,factor(y),fill=variable))+geom_col(width=.6,colour="black",linewidth=.25)+geom_text(data=S[value>=.05],aes(x=mid,y=factor(y),label=sprintf("%.0f",100*value)),inherit.aes=FALSE,size=8/.pt)+scale_fill_manual(values=c(Organics="#A8D5A2",Sulfate="#F2A65A",Nitrate="#9CC3E6"),breaks=c("Organics","Sulfate","Nitrate"))+scale_y_discrete(labels=unname(sub(",.*","",LAB[lv])))+scale_x_continuous(expand=expansion(mult=c(0,.03)))+labs(x="Share of organics + sulfate + nitrate (%)",y=NULL)+th+theme(legend.position="top",legend.margin=margin(0,0,-4,0))
# D. Daily mean volume distribution on the 533 matched days: same valid size hours as the analysis
x <- as.data.table(arrow::read_parquet(IN("ascent_SMPS_L2.parquet"),col_select=c("site","hour","concentration_json")))[site%in%S3]
hh <- merge(h[size==TRUE&site%in%S3,.(site,hour,day)],Z[,.(site,day)],by=c("site","day")); x <- merge(x,hh,by=c("site","hour"))
kv <- strsplit(gsub('[{}" ]','',x$concentration_json),","); L <- data.table(i=rep(seq_along(kv),lengths(kv)),x=unlist(kv))[grepl(":",x,fixed=TRUE)]; L[,c("d","v"):=tstrsplit(x,":",fixed=TRUE)][,`:=`(d=as.numeric(d)/1000,v=suppressWarnings(as.numeric(v)))]; source("./ascent_purpleair/scripts/read_helpers.R"); L <- complete_scans(L,1000)[d<=.7987]; L[,x:=NULL]; L[,`:=`(site=x$site[i],day=x$day[i])]
um <- sort(unique(L$d)); L[,k:=match(d,um)]; nh <- x[,.(nh=.N),by=.(site,day)]
d1 <- L[,.(dV=sum(v*pi/6*d^3),nb=.N),by=.(site,day,k)][nh,on=.(site,day)][,dV:=dV/nh]      # dV/dlogD, um3/cm3, mean over the day's valid hours
stopifnot(uniqueN(d1[,.(site,day)])==nrow(Z)); cat("\nPanel D: hours with a value, share of hour x bin:",round(mean(d1$nb/d1$nh),4)," bins",length(um),um[1],"to",um[length(um)],"um\n")
d2 <- d1[,.(med=median(dV),lo=quantile(dV,.25),hi=quantile(dV,.75),n=.N),by=.(site,k)][,d:=um[k]][d>=.05]; pk <- d2[,.(peak_um=d[which.max(med)],peak=max(med),at_top=med[which.max(d)]/max(med)),by=site]; print(pk)
d2[,site:=factor(site,S3)]; nl <- setNames(sprintf("%s (%d days)",sub(",.*","",LAB[S3]),Z[,.N,by=site][match(S3,site)]$N),S3)
E <- ggplot(d2,aes(d,med,colour=site,fill=site,linetype=site))+geom_ribbon(aes(ymin=lo,ymax=hi),alpha=.16,colour=NA)+geom_line(linewidth=.7)+scale_x_log10(breaks=c(.05,.1,.2,.4,.8),labels=c("0.05","0.1","0.2","0.4","0.8"),expand=expansion(mult=.02))+scale_y_continuous(breaks=c(0,5,10,15,20),expand=expansion(mult=c(0,.30)))+scale_colour_manual(values=COL,labels=nl)+scale_fill_manual(values=COL,labels=nl)+scale_linetype_manual(values=c("solid","longdash","dotdash"),labels=nl)+
 labs(x=expression("Particle diameter ("*mu*"m)"),y=expression("dV/dlog"*D[p]*" ("*mu*m^3*" "*cm^-3*")"))+th+theme(legend.position=c(.02,1.0),legend.justification=c(0,1),legend.key.width=unit(22,"pt"),legend.background=element_blank())
fwrite(o,file.path(FO,"panel_b.csv")); fwrite(dcast(S,site~variable,value.var="value"),file.path(FO,"panel_c.csv")); fwrite(d2,file.path(FO,"panel_d.csv"))
p <- (A+B+plot_layout(widths=c(1.25,1)))/(C+E+plot_layout(widths=c(1,1.1)))+plot_annotation(tag_levels="A")
ggsave(file.path(FO,"figure1_sites.png"),p,width=7.2,height=6.2,dpi=300,bg="white"); cat("\nDONE\n")
