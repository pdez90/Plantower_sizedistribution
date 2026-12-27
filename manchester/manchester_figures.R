
# Run after the other four scripts (uses their objects)
suppressMessages({library(ggplot2);library(patchwork)})
th<-theme_classic(base_size=11)+theme(axis.text=element_text(size=10,colour="black"),plot.title=element_text(size=11),panel.grid.major=element_line(colour="grey92"),legend.position="bottom",legend.text=element_text(size=10))
um<-"\u00b5m"; blue<-"#1F5A99"; org<-"#C4561A"; gry<-"#6B6B6B"
# Shows: figure1.png: Main test: dot plot of the change in prediction error, signal minus volume, across; planned tests down. Main difference -0.170; only diameters cut by 20% favor volume (+0.034).
# Methods: figure1.png
# 1. Daily PurpleAir PM2.5 was predicted from modeled signal or total volume to 2.5 um, with humidity and temperature.
# 2. Each calendar month was predicted from the other months.
# 3. Points are differences in root mean square error of the logarithm; bars are 95% intervals from resampling weeks.
f<-copy(P)[c(1,4:11,12)]; f[,lab:=c("Main test","Equation 16 response","FIDAS diameters reduced 20%","FIDAS diameters reduced 10%","FIDAS diameters increased 10%","FIDAS diameters increased 20%","Suspect-flagged data included","Monitors PA1 and PA6 only","Linear time trend added","SMPS sizes below 0.20 \u00b5m (12 months)")]
f[,lab:=factor(paste0(lab,", ",days," days"),levels=rev(paste0(lab,", ",days," days")))]
g1<-ggplot(f,aes(diff,lab))+geom_vline(xintercept=0,colour=gry,linewidth=.4)+geom_errorbar(aes(xmin=lo,xmax=hi),width=.25,orientation="y",colour=blue)+geom_point(aes(shape=lab==levels(lab)[10]),size=2.6,colour=blue,fill="white",stroke=.9)+scale_shape_manual(values=c(`TRUE`=16,`FALSE`=21),guide="none")+scale_x_continuous(breaks=c(-.3,-.2,-.1,0))+labs(x="Prediction error, modeled signal minus total volume (RMSE of ln PurpleAir)",y=NULL,title="Left of zero: modeled signal predicts PurpleAir better")+th+theme(plot.title.position="plot",axis.title.x=element_text(hjust=1))
ggsave("figure1.png",g1,width=7.2,height=3.8,dpi=300)
# Shows: figure2.png: Size ranges: predictive R2 against upper size of volume (left) and by single size band (right). R2 peaks at 0.99 for volume below 0.5 um and at 0.96 for 0.25-0.30 um; bands above 0.6 um reach at most 0.16.
# Methods: figure2.png
# 1. Added after the main results. Daily PurpleAir was predicted from FIDAS volume in the stated sizes, with humidity and temperature, leaving out each month in turn.
# 2. Left: volume of all particles below each size; horizontal lines are the two modeled signals to 2.5 um.
# 3. Right: volume in one size band at a time; bars are 95% intervals from resampling weeks. Diamonds are the median share of the modeled signal from each band.
a<-ggplot(C,aes(cut,R2_B))+geom_hline(yintercept=c(C$R2_A[1],E$R2_A[3]),colour=org,linetype=c(1,2))+geom_line(colour=blue)+geom_point(colour=blue,size=2)+annotate("text",x=.29,y=c(C$R2_A[1]-.035,E$R2_A[3]-.035),label=c("Modeled signal","Modeled signal (Eq. 16)"),hjust=0,size=3.4,colour=org)+scale_x_log10(breaks=c(.3,.5,.81,1.5,2.5))+scale_y_continuous(limits=c(.5,1),breaks=seq(.5,1,.1))+labs(x=paste0("Volume of all particles below (",um,")"),y="R\u00b2 in excluded months",title="A. Volume up to a size limit")+th+theme(axis.title.x=element_text(margin=margin(t=-28)))
BD[,lab:=factor(sprintf("%.2f-%.2f",from,to),levels=sprintf("%.2f-%.2f",from,to))]
b2<-ggplot(BD,aes(lab))+geom_hline(yintercept=0,colour=gry,linewidth=.3)+geom_errorbar(aes(ymin=lo,ymax=hi),width=.3,colour=blue)+geom_point(aes(y=R2,shape="Volume in band: R\u00b2",colour="Volume in band: R\u00b2"),size=2.2)+geom_point(aes(y=signal_share,shape="Share of modeled signal",colour="Share of modeled signal"),size=2.4)+scale_shape_manual(NULL,values=c("Volume in band: R\u00b2"=16,"Share of modeled signal"=5))+scale_colour_manual(NULL,values=c("Volume in band: R\u00b2"=blue,"Share of modeled signal"=org))+scale_y_continuous(breaks=seq(0,1,.2))+labs(x=paste0("Size band (",um,")"),y="R\u00b2 or share",title="B. One size band at a time")+th+theme(axis.text.x=element_text(angle=60,hjust=1,size=9))
ggsave("figure2.png",a+b2+plot_layout(widths=c(1,1.25)),width=8,height=4.2,dpi=300)
# Shows: figure3.png: Ratio analysis: scatter of daily PurpleAir/reference ratio on modeled response to 2.5 um (R2 0.57, rising) and to 0.81 um (R2 0.20, falling), and simulated coefficients, all below the observed 1.21.
# Methods: figure3.png
# 1. Days with PurpleAir and reference means of at least 1 ug/m3. Response is modeled signal divided by volume over the same sizes; lines are linear fits.
# 2. Panel C: 500 simulated records per case, with FIDAS errors entering both the sizes and the reference.
# 3. Points are medians and bars the central 95% of simulations; the dashed line and band are the observed coefficient and its 95% interval.
sc<-function(x,tt,xl) ggplot(r,aes(.data[[x]],ratio))+geom_point(size=.8,alpha=.35,colour=blue)+geom_smooth(method="lm",formula=y~x,se=TRUE,colour=org,fill=org,alpha=.2,linewidth=.8)+labs(x=xl,y="PurpleAir / reference PM2.5",title=tt)+scale_y_continuous(limits=c(0,3.4),oob=scales::oob_keep)+th
pa1<-sc("R25","A. Sizes to 2.5 \u00b5m",paste0("Modeled response (1/",um,")")); pb1<-sc("R081","B. Sizes to 0.81 \u00b5m",paste0("Modeled response (1/",um,")"))
z<-rbind(Z[stat=="elas"&kind=="bands"&err>0,.(truth,err,med,lo,hi,k="Counts")],ZD[stat=="elas",.(truth,err,med,lo,hi,k="Diameters")]); z[,`:=`(x=factor(paste0(err*100,"%"),levels=c("5%","10%","20%")),truth=ifelse(truth=="volume","PurpleAir follows volume","PurpleAir follows modeled signal"))]
oc<-c(cf(1:nrow(r)),q3(vapply(w[1:2000],cf,0)))
pc<-ggplot(z,aes(x,med,colour=truth,shape=truth))+annotate("rect",xmin=-Inf,xmax=Inf,ymin=oc[2],ymax=oc[3],fill="grey85")+geom_hline(yintercept=0,colour=gry,linewidth=.3)+geom_hline(yintercept=oc[1],linetype=2)+geom_errorbar(aes(ymin=lo,ymax=hi),width=.25,position=position_dodge(.5))+geom_point(size=2.3,position=position_dodge(.5))+facet_wrap(~k,labeller=as_labeller(c(Counts="Errors in counts",Diameters="Errors in diameters")))+scale_colour_manual(NULL,values=c(org,blue))+scale_shape_manual(NULL,values=c(17,16))+scale_y_continuous(limits=c(-1.4,1.6),breaks=seq(-1,1.5,.5))+labs(x="Size of daily FIDAS error",y="Coefficient of ln response",title="C. Simulations; dashed line, observed")+th+theme(strip.background=element_blank(),strip.text=element_text(size=10))
ggsave("figure3.png",(pa1|pb1)/pc+plot_layout(heights=c(1,1)),width=7.2,height=7,dpi=300)

