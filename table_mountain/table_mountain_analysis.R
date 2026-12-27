#!/usr/bin/env Rscript
# Table Mountain (BOS), Zenodo 5764982: is the PMS5003 model's error in the optics or in the sensor response?
# Usage: Rscript table_mountain_analysis.R <folder with bos_*.csv> <output folder>
# Follows table_mountain_plan.md. Blocks marked ADDED were written after the planned results were seen.
suppressMessages({library(data.table);library(ggplot2)}); setDTthreads(2)
a <- if(exists("TM_ARGS")) TM_ARGS else commandArgs(TRUE); IN <- a[1]; OUT <- a[2]; w <- function(x,f) fwrite(x,file.path(OUT,f))
num <- function(x){for(j in names(x)[-1]) set(x,j=j,value=suppressWarnings(as.numeric(x[[j]]))); x[,time:=as.POSIXct(DateTimeUTC,tz="UTC")][]}
nd <- num(fread(file.path(IN,"bos_neph_and_ambient.csv"))); pa <- num(fread(file.path(IN,"bos_pa.csv")))
dm <- num(fread(file.path(IN,"bos_dmps.csv"),skip=1)); D <- as.numeric(strsplit(readLines(file.path(IN,"bos_dmps.csv"),1),",")[[1]][-1])
N <- as.matrix(dm[,paste0("N",1:40),with=FALSE])*log10(.8/.01)/39            # dN/dlogD to particles per cm3 in each bin

# ---- optics (Mie scattering efficiency) and sensor response (same functions as ASCENT and Manchester)
qsca <- function(D,m,lam) vapply(D,function(d){x<-pi*d/lam;mx<-m*x;n_<-as.integer(x+4*x^(1/3)+2);k<-as.integer(max(n_,Mod(mx))+16)
  L<-complex(k+1);for(n in k:1) L[n]<-n/mx-1/(L[n+1]+n/mx); p0<-cos(x);p1<-sin(x);c0<- -sin(x);c1<-cos(x);q<-0
  for(n in 1:n_){p<-(2*n-1)*p1/x-p0;cc<-(2*n-1)*c1/x-c0;xi<-complex(real=p,imaginary=-cc);xi1<-complex(real=p1,imaginary=-c1)
    ta<-L[n+1]/m+n/x;tb<-L[n+1]*m+n/x;aa<-(ta*p-p1)/(ta*xi-xi1);b<-(tb*p-p1)/(tb*xi-xi1);q<-q+(2*n+1)*(Mod(aa)^2+Mod(b)^2);p0<-p1;p1<-p;c0<-c1;c1<-cc}
  2*q/x^2},0)
stopifnot(abs(qsca(10*.657/pi,complex(real=1.5,imaginary=0),.657)-2.8820)<1e-3)   # published value
ours <- complex(real=1.52,imaginary=.002); paper <- complex(real=1.53,imaginary=.017)
S  <- function(d) ifelse(d<.3,1,exp(approx(log(c(.3,.4,.7,1,2,10)),log(c(1,.724,.34,.135,.047,.01)),log(d),rule=2)$y))
P  <- function(d) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),d,yleft=0,yright=1)$y
E16<- function(d) pmin(1,exp(-3.22*log10(d/.3)))
sc <- function(m,lam,Tf=function(d) 1,k=1) as.vector(N%*%(qsca(D*k,m,lam)*pi/4*(D*k)^2*Tf(D*k)))      # Mm-1
vol<- function(cut) as.vector(N[,D<cut,drop=FALSE]%*%(pi/6*D[D<cut]^3))

# ---- Part 1. calculated against measured scattering, hourly
C <- data.table(time=dm$time,o550=sc(ours,.55),o700=sc(ours,.70),j550=sc(paper,.55),j700=sc(paper,.70))
h <- merge(nd,C,by="time")[is.finite(bsp1_550)&is.finite(bsp1_700)&bsp1_550>0]
st<- function(z,c,m,lab,ix,lam){z<-z[is.finite(z[[m]])&z[[m]]>0];r<-z[[c]]/z[[m]];data.table(hours_used=lab,index=ix,wavelength_nm=lam,measured=m,hours=nrow(z),median_ratio=median(r),p10=quantile(r,.1),p90=quantile(r,.9),R2_log=cor(log(z[[c]]),log(z[[m]]))^2)}
P1<- rbindlist(lapply(c("at least 5 Mm-1","all"),function(l){q<-if(l=="all") h else h[bsp1_550>=5]
  rbind(st(q,"o550","bsp1_550",l,"1.52+0.002i",550),st(q,"o700","bsp1_700",l,"1.52+0.002i",700),st(q,"j550","bsp1_550",l,"1.53+0.017i",550),st(q,"j700","bsp1_700",l,"1.53+0.017i",700),st(q,"o550","bsp10_550",l,"1.52+0.002i",550))}))
w(P1,"scattering_comparison.csv"); print(P1)
g <- h[bsp1_550>=5]; M1 <- g[,.(hours=.N,median_ratio=median(o550/bsp1_550),p10=quantile(o550/bsp1_550,.1),p90=quantile(o550/bsp1_550,.9),R2_log=cor(log(o550),log(bsp1_550))^2,measured_700_550=median(bsp1_700/bsp1_550),calculated_700_550=median(o700/o550)),by=.(month=format(time,"%Y-%m"))]
w(M1,"scattering_by_month.csv"); print(M1)

# ---- Part 2. PurpleAir, daily
al <- seq(0,2,.25); X <- data.table(time=dm$time,mie=sc(ours,.657),fig5=sc(ours,.657,function(d) S(d)*P(d)),eq16=sc(ours,.657,E16),Sonly=sc(ours,.657,S),Ponly=sc(ours,.657,P),v05=vol(.5),vtot=vol(1))
for(k in al) X[,paste0("a",k):=sc(ours,.657,function(d) S(d)*P(d)^k)]
# ADDED: other volume cutoffs, position of the small-particle decrease, scaled diameters
cuts <- c(.2,.25,.3,.35,.4,.6,.7); mids <- c(.10,.13,.15,.17,.19,.21,.23,.25,.27,.30); scl <- c(.9,1.1,1.2,1.32)
for(k in cuts) X[,paste0("vol_below_",k):=vol(k)]
for(k in mids) X[,paste0("decrease_at_",k):=sc(ours,.657,function(d) S(d)/(1+(d/k)^(-22.16)))]
for(k in scl) X[,c(paste0("fig5_diam_x",k),paste0("eq16_diam_x",k)):=.(sc(ours,.657,function(d) S(d)*P(d),k),sc(ours,.657,E16,k))]
z <- merge(merge(nd[,.(time,b550=bsp1_550,b700=bsp1_700,b10=bsp10_550,temp=T_ambient,rh=RH_ambient)],X,by="time"),
  pa[,.(time,pa=(pm2_5_cf_1+pm2_5_cf_1_b)/2,ch=(p_0_3_um+p_0_3_um_b)/2,stp=pressure/1013.25*273.15/(current_temp_C+273.15))],by="time")
z <- z[complete.cases(z)&b550>0&b700>0]; z[,meas:=b550*(b700/b550)^(log(.657/.55)/log(.7/.55))]
z[,`:=`(meas5=meas*fig5/mie,meas16=meas*eq16/mie,measS=meas*Sonly/mie,measP=meas*Ponly/mie)]      # measS, measP: ADDED
pv <- setdiff(names(z),c("time","b550","b700","b10","temp","rh","pa","ch","stp")); for(v in pv) set(z,j=v,value=z[[v]]*z$stp)
z[,day:=as.IDate(time)]; prep <- function(x){x[,`:=`(mon=format(day,"%Y-%m"),wk=as.integer(floor((as.integer(day)-4)/7)),rh2=rh^2)];setorder(x,day);x[]}
dall <- prep(z[,c(.(nh=.N),lapply(.SD,mean)),by=day,.SDcols=setdiff(names(z),c("time","day"))][nh>=18]); d <- dall[b550>=5]; cat("days",nrow(dall),"; primary",nrow(d),"\n")
met <- c("rh","rh2","temp"); rms <- function(e) sqrt(mean(e^2)); q3 <- function(v) quantile(v,c(.025,.975),names=FALSE)
lomo <- function(d,y,xs){X<-as.matrix(cbind(1,d[,..xs]));e<-numeric(nrow(d));for(m in unique(d$mon)){i<-d$mon==m;b<-qr.coef(qr(X[!i,]),y[!i]);e[i]<-y[i]-X[i,,drop=FALSE]%*%b};e}
err <- function(d,o,p,extra=NULL){x<-copy(d);x[,`:=`(lx=log(x[[p]]),tt=as.numeric(day-min(day)))];lomo(x,log(d[[o]]),c("lx",met,extra))}
wkd <- function(d,B=5000){set.seed(1);g<-split(seq_len(nrow(d)),d$wk);lapply(1:B,function(b) unlist(g[sample.int(length(g),replace=TRUE)],use.names=FALSE))}
score <- function(d,o,ps,lab,B=5000){y<-log(d[[o]]);E<-sapply(ps,function(p) err(d,o,p));W<-wkd(d,B);r2<-function(i) 1-colSums(E[i,,drop=FALSE]^2)/sum((y[i]-mean(y[i]))^2)
  b<-vapply(W,function(i) c(r2(i),sqrt(colMeans(E[i,,drop=FALSE]^2))),numeric(2*length(ps)));n<-length(ps);dd<-b[n+1:n,,drop=FALSE]-rep(b[n+match("meas",ps),],each=n)
  rr<-sqrt(colMeans(E^2));data.table(days=lab,outcome=o,predictor=ps,n=nrow(d),R2=r2(seq_along(y)),R2_lo=apply(b[1:n,],1,quantile,.025),R2_hi=apply(b[1:n,],1,quantile,.975),RMSE=rr,exponent=sapply(ps,function(p) coef(lm(y~log(d[[p]])+rh+rh2+temp,d))[2]),RMSE_minus_measured=rr-rr["meas"],lo=apply(dd,1,quantile,.025),hi=apply(dd,1,quantile,.975))}
main <- c("meas","mie","fig5","eq16","Sonly","Ponly","v05","vtot","meas5","meas16"); sm <- c("2020-08","2020-09","2020-10")
R <- rbindlist(lapply(c("pa","ch"),function(o) rbind(score(d,o,main,"primary"),score(dall[dall[[o]]>0],o,main,"all days",2000),score(d[!mon%in%sm],o,main,"without Aug-Oct",2000),score(d[mon%in%sm],o,main,"Aug-Oct only",2000))))
hz <- prep(copy(z)[b550>=5&pa>0]); R <- rbind(R,score(hz,"pa",main,"hourly",500),score(hz,"ch",main,"hourly",500)); w(R,"purpleair_predictors.csv"); print(R[days=="primary"])
AL <- rbindlist(lapply(c("pa","ch"),function(o) rbindlist(lapply(unique(d$mon),function(m){k<-d[mon!=m];data.table(outcome=o,left_out=m,alpha=al[which.min(sapply(al,function(q) rms(err(k,o,paste0("a",q)))))])})))); w(AL,"attenuation_strength.csv"); print(AL[,.N,by=.(outcome,alpha)])
# ADDED: paired differences and exploratory variants
pair <- function(o,A,B,lab="primary",dd=d,extra=NULL){y<-log(dd[[o]]);ea<-err(dd,o,A,extra);eb<-err(dd,o,B,extra);bt<-vapply(wkd(dd),function(i) rms(ea[i])-rms(eb[i]),0);data.table(check=lab,outcome=o,A,B,n=nrow(dd),R2_A=1-sum(ea^2)/sum((y-mean(y))^2),R2_B=1-sum(eb^2)/sum((y-mean(y))^2),RMSE_A_minus_B=rms(ea)-rms(eb),lo=q3(bt)[1],hi=q3(bt)[2])}
prs <- list(c("mie","meas"),c("Sonly","mie"),c("Ponly","mie"),c("fig5","mie"),c("fig5","Sonly"),c("measS","meas"),c("measP","meas"),c("meas5","measS"),c("fig5","v05"),c("eq16","v05"),c("mie","v05"),c("fig5","vtot"))
PR <- rbindlist(lapply(c("pa","ch"),function(o) rbind(rbindlist(lapply(prs,function(q) pair(o,q[1],q[2]))),pair(o,"fig5","v05","time trend added",extra="tt"),pair(o,"Sonly","fig5","time trend added",extra="tt"),pair(o,"fig5","v05","days below 100 Mm-1",d[b550<100]),pair(o,"Sonly","fig5","days below 100 Mm-1",d[b550<100])))); w(PR,"paired_differences.csv"); print(PR)
EX <- rbindlist(lapply(c("pa","ch"),function(o) score(d,o,c("meas","v05","fig5","eq16",grep("vol_below|decrease|diam_x",pv,value=TRUE)),"primary",2000))); w(EX,"exploratory_variants.csv")
w(d[,c("day","nh","b550","b700","b10","rh","temp","pa","ch",main),with=FALSE],"daily_values.csv")

# ---- figure
# Shows: (a) calculated against measured hourly scattering; (b) its ratio by month; (c) variation in daily PurpleAir values predicted by scattering and particle volume, calculated and measured.
# Methods:
# 1. Scattering calculated by Mie theory from sizes of 0.01 to 0.8 um (index 1.52+0.002i); hours with at least 5 Mm-1 measured.
# 2. Daily ln(PurpleAir) regressed on ln(predictor), RH, RH squared and temperature; each month predicted from the others.
# 3. Points are predictive R squared; lines are 95% intervals from resampling weeks.
th <- theme_classic(base_size=8)+theme(axis.text=element_text(size=7,colour="black"),plot.title=element_text(size=8),plot.tag=element_text(face="bold",size=10),strip.background=element_blank(),strip.text=element_text(size=8,hjust=0),legend.position="none")
pA <- ggplot(g,aes(bsp1_550,o550))+geom_point(size=.25,alpha=.15,colour="#2A6F97")+geom_abline(slope=1,intercept=0,linewidth=.4)+scale_x_log10(breaks=c(10,100,1000))+scale_y_log10(breaks=c(10,100,1000))+annotate("text",x=1500,y=900,label="1:1",size=2.5,hjust=0)+
  labs(x="Measured scattering (1/Mm)",y="Calculated scattering (1/Mm)",tag="a")+th
M1[,mid:=as.Date(paste0(month,"-15"))]; pB <- ggplot(M1,aes(mid,median_ratio))+annotate("rect",xmin=as.Date("2020-02-01"),xmax=as.Date("2021-01-31"),ymin=.8,ymax=1.25,fill="grey90")+geom_hline(yintercept=1,linewidth=.4)+geom_linerange(aes(ymin=p10,ymax=p90),colour="#2A6F97",linewidth=.5)+geom_point(colour="#2A6F97",size=1.6)+
  scale_x_date(breaks=as.Date(c("2020-03-15","2020-06-15","2020-09-15","2020-12-15")),date_labels="%b")+labs(x="Month, 2020 to 2021",y="Calculated / measured",tag="b")+th
lb <- c(vtot="Total volume",v05="Volume below 0.5 µm",mie="Scattering, perfect sensor",Ponly="+ small-particle loss only",fig5="+ both (Figure 5-informed)",Sonly="+ sizing loss only",meas="Scattering, perfect sensor ",measP="+ small-particle loss only ",meas5="+ both (Figure 5-informed) ",measS="+ sizing loss only ")
F <- rbindlist(lapply(c("pa","ch"),function(o) score(d,o,names(lb),"primary"))); w(F,"figure_panel_c.csv"); F[,`:=`(lab=factor(lb[predictor],rev(lb)),src=factor(fifelse(predictor%in%c("vtot","v05"),"Volume",fifelse(grepl("^meas",predictor),"Measured scattering","Calculated scattering")),c("Volume","Calculated scattering","Measured scattering")),out=factor(outcome,c("pa","ch"),c("PurpleAir PM2.5","PurpleAir count above 0.3 µm")))]
pC <- ggplot(F,aes(R2,lab,colour=src,shape=src))+geom_linerange(aes(xmin=R2_lo,xmax=R2_hi),linewidth=.5)+geom_point(size=1.8)+facet_grid(src~out,scales="free_y",space="free_y")+scale_colour_manual(values=c("#6B6B6B","#2A6F97","#B5541C"))+scale_x_continuous(breaks=seq(.75,.95,.05))+
  labs(x="Variation in daily value predicted in excluded months (R²)",y=NULL,tag="c")+th+theme(strip.text.y=element_text(angle=0),panel.grid.major.x=element_line(colour="grey90",linewidth=.3),panel.spacing.x=unit(10,"pt"))
png(file.path(OUT,"table_mountain_figure.png"),width=7.2,height=5.6,units="in",res=400)
grid::grid.newpage(); L<-grid::grid.layout(2,2,heights=c(.43,.57)); grid::pushViewport(grid::viewport(layout=L)); v<-function(r,c) grid::viewport(layout.pos.row=r,layout.pos.col=c)
print(pA,vp=v(1,1)); print(pB,vp=v(1,2)); print(pC,vp=v(2,1:2)); invisible(dev.off())
