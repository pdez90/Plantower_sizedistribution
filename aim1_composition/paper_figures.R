# paper_figures.R
# Early drawings; the figures of the paper are listed in PAPER_NUMBERS.md. The panel tables written here are used by figures/figures_S1_to_S6.R.
# Figure 4 of a draft, now Figure S2 (why size information does not improve calibration), and Figures 3 and 5 redrawn with text of at least 8 pt at 7.0 in wide.
#   1  split of the size coefficient in the calibration into two parts, by site, with intervals (weeks resampled, everything refitted)
#   2  is the opposition enough to explain the missing improvement? Extra simulations with size made unrelated to PM2.5
# Run after paper_followups.R and paper_followups_V1.R: Rscript paper_figures.R 2>&1 | tee paper_figures_log.txt     writes output/fig_* only
HERE1 <- "./aim1_composition"
source(file.path(HERE1,"paper_setup.R")); source(file.path(HERE1,"explain_calibrate_figure.R")); set.seed(4); NSIM <- 500; B <- 4000
SIM_BY_SITE <- TRUE
VER <- c(V3="Figure 5 version (main)",V1="Equation 16"); V0 <- list(V3=copy(D$V3),V1=copy(D$V1))
W <- cbind(1,D$rh,D$rh^2,D$tc); rs <- function(x,y) y-x%*%fit(x,y)
split1 <- function(i,V) { w <- W[i,,drop=FALSE]; v <- V[i]; x <- cbind(w,D$ly[i],v); b <- fit(x,D$lp[i]); se <- sum((D$lp[i]-x%*%b)^2); y <- cbind(w,v); k <- fit(y,D$ly[i]); su <- sum((D$ly[i]-y%*%k)^2); den <- b[5]^2*su+se
  s <- -b[5]*b[6]*su/den; a <- k[5]*se/den; f <- fit(cbind(w,D$lp[i],v),D$ly[i])[6]; stopifnot(abs(s+a-f)<1e-6); c(sensor=s,assoc=a,net=f,offset=-100*a/s,partial_r=cor(rs(w,v),rs(w,D$ly[i]))) }
wkix <- lapply(IX,function(i) split(i,D$week[i]))
CMP <- rbindlist(lapply(names(VER),function(v) { set.seed(5); V <- V0[[v]]; bb <- mclapply(seq_len(B),function(q) sapply(S3,function(s) { w <- wkix[[s]]; split1(unlist(w[sample(length(w),replace=TRUE)],use.names=FALSE),V) }),mc.cores=NC)
  pt <- sapply(IX,split1,V=V); st <- rownames(pt); arr <- simplify2array(bb); rbindlist(lapply(S3,function(s) data.table(version=v,site=s,part=st,est=pt[,s],lo=apply(arr[,s,],1,q95)[1,],hi=apply(arr[,s,],1,q95)[2,],share_above_zero=rowMeans(arr[,s,]>0)))) }))
fwrite(CMP,O("fig_components.csv")); cat("\n== Split of the size coefficient in the calibration (95% interval, weeks resampled, all fits repeated)\n   sensor = conditional sensor-response component; assoc = size-concentration association component; net = calibration coefficient; offset = % of the first cancelled by the second\n")
print(dcast(CMP[,cell:=fifelse(part=="offset",sprintf("%.0f%% (%.0f, %.0f)",est,lo,hi),sprintf("%+.3f (%+.3f, %+.3f)",est,lo,hi))],version+factor(part,unique(part))~factor(site,S3),value.var="cell"))
cat("\nShare of resamples above zero\n"); print(dcast(CMP[part%in%c("sensor","assoc","net")],version+part~factor(site,S3),value.var="share_above_zero"))
cat("\nSame components rounded to two decimals, and whether they add to the rounded net\n"); print(dcast(CMP[part%in%c("sensor","assoc","net")],version+site~part,value.var="est")[,.(version,site,sensor=round(sensor,2),assoc=round(assoc,2),net=round(net,2),adds=round(sensor,2)+round(assoc,2)-round(net,2)<.001&round(sensor,2)+round(assoc,2)-round(net,2)>-.001)])

NEW <- rbindlist(lapply(names(VER),function(v) { D[,V3:=V0[[v]]]; SIM_SIZING <<- if(v=="V1") H$sizing_eff else eff_table1; source(file.path(HERE1,"simulation.R"))
  BS <<- lapply(IX,function(i) fit(XB[i,],D$lr[i])); SIM_FITTED <<- function(V,S1) { x <- XB; x[,6] <- V; x[,7:8] <- S1; o <- numeric(N); for(s in S3) o[IX[[s]]] <- x[IX[[s]],]%*%BS[[s]]; o }
  VD <<- D$V3; for(i in IX) { w <- W[i,]; r0 <- rs(w,D$V3[i]); r1 <- rs(cbind(w,D$ly[i]),D$V3[i]); VD[i] <<- as.vector(D$V3[i]-r0+r1*sd(r0)/sd(r1)) }
  K2 <- function(...,decor=FALSE) { x <- K(...); x$decor <- decor; x }
  cs <- list(K2("Theory, everything measured"),K2("Theory, link to PM2.5 removed",decor=TRUE),K2("Theory, particle mix shuffled",shuffle=TRUE),K2("Fitted at each site",truth="site"),K2("Fitted at each site, link to PM2.5 removed",truth="site",decor=TRUE),K2("Fitted at each site, particle mix shuffled",truth="site",shuffle=TRUE))
  set.seed(6); rbindlist(lapply(cs,function(k) { x <- do.call(rbind,mclapply(seq_len(NSIM),function(i) one(k),mc.cores=NC)); x <- x[,c(7,1,(ncol(x)-2):ncol(x))]; data.table(version=v,case=k$name,stat=c("MAE cut, mean","R2 gain, mean",paste("MAE cut,",LB[S3])),median=apply(x,2,median),lo=apply(x,2,q95)[1,],hi=apply(x,2,q95)[2,]) })) }))
D[,V3:=V0$V3]; fwrite(NEW,O("fig_extra_simulations.csv")); cat("\n== Gain from size in held-out months when size is, or is not, linked to PM2.5 (median and 95% range of 500 simulations)\n")
print(dcast(NEW[,cell:=sprintf("%+.3f (%+.3f, %+.3f)",median,lo,hi)],version+factor(case,unique(case))~factor(stat,unique(stat)),value.var="cell"))

## ---- Figure 4
T8 <- theme(text=element_text(size=9),axis.text=element_text(size=8,colour="black"),axis.title=element_text(size=9),legend.text=element_text(size=8),legend.title=element_text(size=8.5),plot.title=element_text(size=9.5),panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),legend.position="bottom",legend.margin=margin(0,0,0,0))
sl <- rev(unname(LB[S3])); c4 <- CMP[version=="V3"][,y:=match(LB[site],sl)]
pA <- ggplot(c4[part%in%c("sensor","assoc")][,`:=`(p=factor(part,c("sensor","assoc"),c("Conditional sensor response","Size\u2013concentration association")),yy=y+fifelse(part=="sensor",.16,-.16))],aes(est,yy,colour=p,shape=p))+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_linerange(aes(xmin=lo,xmax=hi),linewidth=.7)+geom_point(size=2.2)+
  scale_colour_manual(values=c("#1f4e79","#D55E00"))+scale_shape_manual(values=c(16,17))+scale_y_continuous(breaks=1:3,labels=sl,limits=c(.5,3.5))+labs(x="Component of the size coefficient",y=NULL,colour=NULL,shape=NULL,title="a  Two opposing components")+theme_bw()+T8+guides(colour=guide_legend(nrow=2),shape=guide_legend(nrow=2))
pB <- ggplot(c4[part=="net"],aes(est,y))+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_linerange(aes(xmin=lo,xmax=hi),linewidth=.7,colour="grey25")+geom_point(size=2.4,shape=15,colour="grey25")+scale_y_continuous(breaks=1:3,labels=sl,limits=c(.5,3.5))+labs(x="Net calibration coefficient on size",y=NULL,title="b  Their sum")+theme_bw()+T8
xr <- range(c(c4[part%in%c("sensor","assoc","net")]$lo,c4[part%in%c("sensor","assoc","net")]$hi)); pA <- pA+coord_cartesian(xlim=xr); pB <- pB+coord_cartesian(xlim=xr)
rows <- c(`1 Known response, everything measured`="Published response, all measured",`9 Case 1, particle mix unrelated to mass`="  and size unrelated to PM2.5",`3 Particles above 0.81 um missed`="  but particles above 0.81 \u00b5m missed",`4 Noisy size and composition data`="  but noisy size and composition data",`5 Reference noise 10%`="  but 10% reference noise",`7 Cases 3, 4 and 5 together`="  with all three limits")
C1 <- rbindlist(lapply(names(VER),function(v) { f <- if(v=="V3") "fu" else "fuV1"; a <- fread(O(paste0(f,"_A_simulation.csv")))[stat=="MAE cut, months | size"&case%in%names(rows),.(row=rows[case],est=median,lo,hi)]
  n <- NEW[version==v&stat=="MAE cut, mean"&case%in%c("Fitted at each site","Fitted at each site, particle mix shuffled"),.(row=c("Response fitted at each site","  and size unrelated to PM2.5 ")[match(case,c("Fitted at each site","Fitted at each site, particle mix shuffled"))],est=median,lo,hi)]
  o <- fread(O(paste0(f,"_C_paired_intervals.csv")))[question=="Calibrate"&test=="Months held out"&site=="Mean"&added=="+ size",.(row="Observed",est=change,lo=refit_lo,hi=refit_hi)]; rbind(a,n,o)[,version:=v] }))
rl <- c(unname(rows),"Response fitted at each site","  and size unrelated to PM2.5 ","Observed"); C1[,`:=`(y=length(rl)+1-match(row,rl)+fifelse(version=="V3",.15,-.15),vv=factor(c(V3="Main version",V1="Equation 16 version")[version],c("Main version","Equation 16 version")))]; fwrite(C1,O("fig4_panel_c.csv")); cat("\n== Figure 4c values: reduction in MAE from adding size, held-out months, mean of three sites\n"); print(C1[,.(version,row,est=round(est,3),lo=round(lo,3),hi=round(hi,3))])
pC <- ggplot(C1,aes(est,y,shape=vv,colour=vv))+annotate("rect",xmin=-Inf,xmax=Inf,ymin=.5,ymax=1.5,fill="grey92")+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_linerange(aes(xmin=lo,xmax=hi),linewidth=.6)+geom_point(size=2,fill="white")+scale_shape_manual(values=c(16,21))+scale_colour_manual(values=c("#1f4e79","#5b8fb9"))+
  scale_y_continuous(breaks=length(rl):1,labels=rl,limits=c(.5,length(rl)+.5),expand=c(0,0))+labs(x="Reduction in calibration MAE from adding size, held-out months (\u00b5g/m\u00b3)",y=NULL,shape="Size response",colour="Size response",title="c  Simulated and observed improvement, mean of three sites")+theme_bw()+T8+theme(axis.text.y=element_text(hjust=0),plot.margin=margin(5.5,9,5.5,5.5))
gA <- ggplotGrob(pA); gB <- ggplotGrob(pB); gC <- ggplotGrob(pC); gB$heights <- gA$heights                      # same panel height in a and b
png(O("fig4_why_no_improvement.png"),width=7,height=6.3,units="in",res=600); grid::grid.newpage(); grid::pushViewport(grid::viewport(layout=grid::grid.layout(2,2,heights=grid::unit(c(1,1.45),"null"),widths=grid::unit(c(1,1),"null"))))
for(k in 1:3) { grid::pushViewport(grid::viewport(layout.pos.row=c(1,1,2)[k],layout.pos.col=list(1,2,1:2)[[k]])); grid::grid.draw(list(gA,gB,gC)[[k]]); grid::popViewport() }; invisible(dev.off())

## ---- Figure 3, same data and design, larger text
explain_calibrate_figure(fread(O("fu_C_paired_intervals.csv")),O("fig3_explain_vs_calibrate.png"),7,5.8,600,large=TRUE)


## ---- Figure 5, five sites and JPL
tr <- fread(O("transfer_scores.csv")); mo <- c("Uncorrected","EPA correction","+ humidity, temp.","+ core composition"); ml <- c("Uncorrected","EPA correction","Humidity and temperature","Humidity, temperature and composition"); s5 <- c(LookRock="Look Rock",QueensCollege="Queens College",Rubidoux="Rubidoux",SouthDeKalb="South DeKalb",Lawrenceville="Lawrenceville",Mean="Mean of five ASCENT sites",JPL="JPL, filter reference")
z5 <- tr[set%in%c("Main","JPL outside test")&model%in%mo,.(site,model,MAE)]; stopifnot(nrow(z5)==24); z5 <- rbind(z5,z5[site!="JPL",.(site="Mean",MAE=mean(MAE)),by=model],use.names=TRUE); z5[,`:=`(m=factor(ml[match(model,mo)],ml),y=length(s5)+1-match(site,names(s5)))][,y:=y+c(0,.28,0,-.28)[as.integer(m)]]; cat("\n== Figure 5 values\n"); print(dcast(z5,factor(site,names(s5))~m,value.var="MAE")[,lapply(.SD,function(x) if(is.numeric(x)) round(x,2) else x)])
p5 <- ggplot(z5,aes(MAE,y,shape=m,colour=m,fill=m))+annotate("rect",xmin=-Inf,xmax=Inf,ymin=1.5,ymax=2.5,fill="grey92")+geom_point(size=2.4,stroke=.8)+scale_shape_manual(values=c(4,23,21,24))+scale_colour_manual(values=c("grey45","grey15","#1f4e79","#D55E00"))+scale_fill_manual(values=c(NA,"grey15","white","#D55E00"))+scale_y_continuous(breaks=length(s5):1,labels=s5,limits=c(.5,length(s5)+.5),expand=c(0,0))+scale_x_continuous(limits=c(0,8),breaks=0:8,expand=c(0,0))+
  labs(x="Mean absolute error at the site left out (\u00b5g/m\u00b3)",y=NULL,shape=NULL,colour=NULL,fill=NULL)+theme_bw()+T8+theme(legend.text=element_text(size=8.5),axis.text=element_text(size=8.5,colour="black"),plot.margin=margin(6,10,4,4))+guides(shape=guide_legend(nrow=2,byrow=TRUE),colour=guide_legend(nrow=2,byrow=TRUE),fill=guide_legend(nrow=2,byrow=TRUE))
ggsave(O("fig5_transfer.png"),p5,width=7,height=4,dpi=600)
cat("\nPNG files are 600 dpi at 7.0 in wide\nDONE\n")
