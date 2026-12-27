# Figure 1: US and UK monitoring locations, relative measurement bias, composition, particle sizes and instrument size ranges.
# Reads the tables in its own folder (made by figure_1_us_uk_data.R). No model is fitted. Run in this folder: Rscript figure_1_us_uk.R
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid)})
th <- theme_classic(base_size=9)+theme(axis.text=element_text(size=8,colour="black"),axis.title=element_text(size=9),legend.text=element_text(size=8),legend.title=element_blank(),legend.key.size=unit(10,"pt"),plot.title=element_text(face="bold",size=10),plot.title.position="plot",axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),strip.background=element_blank(),strip.text=element_text(size=9))
# A. Albers equal-area conic on a sphere, km
alb <- function(lon,lat,p1,p2,l0,f0) { r <- pi/180; n <- (sin(p1*r)+sin(p2*r))/2; C <- cos(p1*r)^2+2*n*sin(p1*r); f <- function(a) 6371*sqrt(C-2*n*sin(a*r))/n; t <- n*(lon-l0)*r; list(x=f(lat)*sin(t),y=f(f0)-f(lat)*cos(t)) }
us <- function(lon,lat) alb(lon,lat,29.5,45.5,-96,37.5); gb <- function(lon,lat) alb(lon,lat,50,59,-3,54.5)
# The three primary ASCENT stations have the same use as the UK sites since the common evaluation of the physical-optical model.
RL <- c(uk="Physical-optical model, bias, calibration and transfer",transfer="Geographic transfer of calibration",model="Physical-optical model",jpl="Size limits and independent evaluation")
P <- fread("locations.csv"); stopifnot(nrow(P)==10); P[use=="bias",use:="uk"]; P[,role:=factor(RL[use],RL)]
P[country=="US",c("x","y"):=us(lon,lat)]; P[country=="UK",c("x","y"):=gb(lon,lat)]
P[data.table(site=c("Rubidoux","LookRock","SouthDeKalb","QueensCollege","Lawrenceville","LaCasa","TableMountain","JPL","Manchester","London"),dx=c(95,-110,110,45,-110,95,-95,-95,-28,-28),dy=c(0,40,-70,-150,50,0,0,0,0,0),hj=c(0,1,0,0,1,0,1,1,1,1)),`:=`(dx=i.dx,dy=i.dy,hj=i.hj),on="site"]
# Symbols of neighbouring sites are moved apart (km) and joined to the true location by a leader line.
P[,c("sx","sy"):=.(0,0)]; P[data.table(site=c("TableMountain","LaCasa","JPL","Rubidoux"),sx=c(-150,150,-170,150),sy=c(170,-150,150,-170)),`:=`(sx=i.sx,sy=i.sy),on="site"]; P[,c("x0","y0"):=.(x,y)]; P[,c("x","y"):=.(x+sx,y+sy)]
P[site=="QueensCollege",label:="Queens\nCollege"]; P[site=="LaCasa",label:="Denver La Casa"]; P[site=="London",label:="London\nHonor Oak Park"]
map <- function(o,cc,tt) ggplot()+geom_polygon(data=o,aes(x,y,group=group),fill="grey95",colour="grey75",linewidth=.2)+geom_segment(data=P[country==cc&(sx!=0|sy!=0)],aes(x=x0,y=y0,xend=x,yend=y),linewidth=.3,colour="grey30")+geom_point(data=P[country==cc&(sx!=0|sy!=0)],aes(x0,y0),size=.5,colour="black")+geom_point(data=P[country==cc],aes(x,y,shape=role,fill=role),size=2,stroke=.6,show.legend=TRUE)+geom_text(data=P[country==cc],aes(x+dx,y+dy,label=label,hjust=hj),size=8/.pt,lineheight=.85)+
 scale_shape_manual(values=setNames(c(23,21,24,22),RL),drop=FALSE)+scale_fill_manual(values=setNames(c("black","white","grey70","white"),RL),drop=FALSE)+theme_void(base_size=9)+theme(legend.position="none",plot.title=element_text(face="bold",size=10),plot.subtitle=element_text(size=9,hjust=.5))+labs(title=tt,subtitle=c(US="United States",UK="United Kingdom")[cc])
o1 <- fread("us_state_outlines.csv"); o1[,c("x","y"):=us(lon,lat)]; o2 <- fread("uk_outline.csv"); o2[,c("x","y"):=gb(lon,lat)]
A1 <- map(o1,"US","A")+coord_equal(clip="off"); A2 <- map(o2,"UK","")+coord_equal(clip="off",xlim=range(o2$x)+c(-60,20))
lg <- ggplotGrob(map(o1,"US","")+theme(legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=8),legend.key.size=unit(10,"pt"))+guides(shape=guide_legend(ncol=2),fill=guide_legend(ncol=2))); lg <- lg$grobs[[which(grepl("guide-box",lg$layout$name)&vapply(lg$grobs,function(g) !inherits(g,"zeroGrob"),TRUE))[1]]]
# B and C, one order of sites in both
NM <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",QueensCollege="Queens College",Lawrenceville="Lawrenceville",Manchester="Manchester, UK",London="London, UK")
b <- fread("panel_b.csv")[order(site%in%c("Manchester","London"),q50)]; b <- rbind(b[site%in%c("Manchester","London")],b[!site%in%c("Manchester","London")]); lv <- b$site; b[,y:=.I+ifelse(.I>2,.4,0)]
B <- ggplot(b)+geom_vline(xintercept=1,linewidth=.4,linetype=2,colour="grey40")+geom_segment(aes(x=q05,xend=q95,y=y,yend=y),linewidth=.5)+geom_rect(aes(xmin=q25,xmax=q75,ymin=y-.3,ymax=y+.3),fill="grey85",colour="black",linewidth=.4)+geom_segment(aes(x=q50,xend=q50,y=y-.3,yend=y+.3),linewidth=1)+
 scale_x_log10(breaks=c(.5,1,2),labels=c("0.5","1","2"),expand=expansion(mult=.06))+scale_y_continuous(breaks=b$y,labels=sprintf("%s\n(%d days)",NM[b$site],b$n),limits=c(.5,7.9))+labs(x=expression("Daily PurpleAir/reference "*PM[2.5]*" ratio"),y=NULL,title="B")+th
S <- melt(fread("panel_c.csv"),id.vars="site",variable.factor=FALSE); S[,variable:=factor(variable,c("Nitrate","Sulfate","Organics"))]; S[b,y:=i.y,on="site"]; setorder(S,site,-variable); S[,mid:=100*(cumsum(value)-value/2),by=site]
C <- ggplot(S,aes(100*value,y,fill=variable))+geom_col(width=.6,colour="black",linewidth=.25,orientation="y")+geom_text(data=S[value>=.05],aes(x=mid,y=y,label=sprintf("%.0f",100*value)),inherit.aes=FALSE,size=8/.pt)+scale_fill_manual(values=c(Organics="#A8D5A2",Sulfate="#F2A65A",Nitrate="#9CC3E6"),breaks=c("Organics","Sulfate","Nitrate"))+scale_y_continuous(breaks=b$y,labels=unname(NM[lv]),limits=c(.5,7.9))+scale_x_continuous(expand=expansion(mult=c(0,.03)))+labs(x="Fraction of organics, sulfate\nand nitrate mass (%)",y=NULL,title="C")+th+theme(legend.position="top",legend.margin=margin(0,0,-4,0))
# D
# The position of a legend inside a panel is set differently from ggplot2 3.5.0 on.
new <- packageVersion("ggplot2")>="3.5.0"; lp <- if(new) theme(legend.position="inside",legend.position.inside=c(.01,1.02)) else theme(legend.position=c(.01,1.02))
COL <- c(Rubidoux="#D55E00",LookRock="#009E73",SouthDeKalb="#0072B2",Manchester="#7B3294",London="#444444"); LT <- c(Rubidoux="solid",LookRock="longdash",SouthDeKalb="dotdash",Manchester="solid",London="longdash")
d <- fread("panel_d.csv"); d[,co:=ifelse(site%in%c("Manchester","London"),"United Kingdom","United States")]; n <- unique(d[,.(site,n)]); nl <- setNames(sprintf("%s (%d days)",sub(", UK","",NM[names(COL)]),n$n[match(names(COL),n$site)]),names(COL))
Dp <- function(cc,tt,yl) { s <- intersect(names(COL),d[co==cc]$site); ggplot(d[co==cc][,site:=factor(site,s)],aes(d,med,colour=site,fill=site,linetype=site))+geom_ribbon(aes(ymin=lo,ymax=hi),alpha=.16,colour=NA)+geom_line(linewidth=.7)+scale_x_log10(breaks=c(.05,.1,.2,.4),labels=c("0.05","0.1","0.2","0.4"),expand=expansion(mult=.02))+
 scale_y_continuous(limits=c(0,3.7),breaks=0:3,expand=c(0,0))+scale_colour_manual(values=COL,labels=nl[s])+scale_fill_manual(values=COL,labels=nl[s])+scale_linetype_manual(values=LT,labels=nl[s])+labs(x=expression("Particle diameter ("*mu*"m)"),y=yl,title=tt,subtitle=cc,caption=if(cc=="United States") "Shading: interquartile range of days" else " ")+th+
 lp+theme(legend.justification=c(0,1),legend.key.width=unit(18,"pt"),legend.background=element_blank(),plot.subtitle=element_text(size=9,hjust=.5),plot.caption=element_text(size=8,hjust=0),plot.caption.position="plot") }
stopifnot(max(d$hi)<3)
# E
r <- fread("instrument_ranges.csv"); r[,y:=nrow(r)+1-order]
E <- ggplot(r)+geom_vline(xintercept=2.5,linetype=2,linewidth=.4,colour="grey40")+annotate("text",x=2.5,y=nrow(r)+.75,label="2.5~mu*m",parse=TRUE,hjust=1.12,size=8/.pt)+geom_segment(aes(x=lower_um,xend=upper_um,y=y,yend=y,colour=type),linewidth=2.6)+scale_colour_manual(values=c(Mobility="grey25",Optical="#E69F00"),labels=c(Mobility="Mobility diameter",Optical="Optical diameter"))+
 scale_x_log10(breaks=c(.01,.1,1,10),labels=c("0.01","0.1","1","10"),expand=expansion(mult=.04))+scale_y_continuous(breaks=r$y,labels=r$label,limits=c(.6,nrow(r)+1))+labs(x=expression("Diameter measured ("*mu*"m)"),y=NULL,title="E")+th+(if(new) theme(legend.key.spacing.y=unit(0,"pt")) else theme())+theme(legend.position="top",legend.direction="vertical",legend.justification="left",legend.margin=margin(0,0,-4,0))
draw <- function() { grid.newpage(); pushViewport(viewport(layout=grid.layout(4,1,heights=unit(c(1.12,.26,1.25,1.05),"null"))))
 rw <- function(i,p,w) { pushViewport(viewport(layout.pos.row=i,layout=grid.layout(1,length(p),widths=unit(w,"null")))); for(k in seq_along(p)) { pushViewport(viewport(layout.pos.col=k)); grid.draw(if(inherits(p[[k]],"ggplot")) ggplotGrob(p[[k]]) else p[[k]]); popViewport() }; popViewport() }
 rw(1,list(A1,A2),c(2.1,1)); rw(2,list(lg),1); rw(3,list(B,C),c(1.1,1)); rw(4,list(Dp("United States","D",expression("Normalized dV/dlog"*D[p])),Dp("United Kingdom","",NULL),E),c(1.05,.95,1.3)) }
png("figure1.png",7.2,8.6,units="in",res=400,type="cairo"); draw(); invisible(dev.off())
cairo_pdf("figure1_us_uk.pdf",7.2,8.6); draw(); invisible(dev.off())
