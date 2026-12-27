# explain_calibrate_figure.R   Four-panel figure of paper_followups.R (section C); paper_figures.R draws it again with larger text (large=TRUE).
explain_calibrate_figure <- function(CC,file,width,height,res,large=FALSE) {
g <- copy(CC)[,`:=`(sitef=factor(LB[site],rev(LB)),to=factor(sub("\\+ ","",added),c("size","composition","both"),c("Size","Composition","Both")),test=factor(test,TE,c("Held-out months","Held-out sites")))]
pan <- function(q,t,xl,lim,ttl) { d <- g[question==q&as.integer(test)==t]; d[,y:=as.numeric(sitef)+c(.24,0,-.24)[as.integer(to)]]; off <- d[lo<lim[1]]; on <- d[lo>=lim[1]]
  p <- ggplot(on,aes(change,y,colour=to,shape=to))+annotate("rect",xmin=-Inf,xmax=Inf,ymin=.5,ymax=1.5,fill="grey94")+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_linerange(aes(xmin=pmax(lo,lim[1]),xmax=pmin(hi,lim[2])),linewidth=.6)+geom_point(size=1.6)+
    scale_colour_manual(values=c(Size="#D55E00",Composition="#1f4e79",Both="grey35"),drop=FALSE)+scale_shape_manual(values=c(Size=16,Composition=17,Both=15),drop=FALSE)+scale_y_continuous(breaks=seq_along(LB),labels=rev(LB),limits=c(.5,4.5),expand=c(0,0))+scale_x_continuous(limits=lim,expand=expansion(mult=.03))+labs(x=xl,y=NULL,title=ttl,colour="Added to weather",shape="Added to weather")+
    theme_bw(base_size=9)+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),axis.text=element_text(size=if(large) 8.5 else 8,colour="black"),plot.title=element_text(size=if(large) 9.5 else 9),legend.position="bottom")
  if(large) p <- p+theme(legend.text=element_text(size=8.5),legend.title=element_text(size=9))
  if(nrow(off)) p <- p+geom_segment(data=off,aes(x=lim[1]+.10*diff(lim),xend=lim[1],yend=y),arrow=arrow(length=unit(1.6,"mm")),linewidth=.6,show.legend=FALSE)+geom_text(data=off,aes(x=lim[1]+.12*diff(lim),label=sprintf("%.1f (%.1f to %.1f)",change,lo,hi)),hjust=0,size=if(large) 2.9 else 2.6,show.legend=FALSE)
  p }
rng <- function(q,t) { d <- g[question==q&as.integer(test)==t]; r <- range(c(d$lo,d$hi,0)); r+c(-.02,.02)*diff(r) }
P <- list(pan("Explain",1,"Change in predictive R\u00b2",rng("Explain",1),"a  Explaining the bias, held-out months"),pan("Explain",2,"Change in predictive R\u00b2",c(-4.1,.6),"b  Explaining the bias, held-out sites"),
          pan("Calibrate",1,"Reduction in MAE (\u00b5g/m\u00b3)",rng("Calibrate",1),"c  Calibrating PM2.5, held-out months"),pan("Calibrate",2,"Reduction in MAE (\u00b5g/m\u00b3)",c(-1.15,.15),"d  Calibrating PM2.5, held-out sites"))
gt <- lapply(P,function(p) ggplotGrob(p+theme(legend.position="none"))); lg <- ggplotGrob(P[[1]]); lg <- lg$grobs[[which(grepl("guide-box",lg$layout$name)&!vapply(lg$grobs,inherits,NA,"zeroGrob"))[1]]]
wd <- do.call(grid::unit.pmax,lapply(gt,`[[`,"widths")); gt <- lapply(gt,function(a) {a$widths <- wd; a})
png(file,width=width,height=height,units="in",res=res); grid::grid.newpage(); grid::pushViewport(grid::viewport(layout=grid::grid.layout(3,2,heights=grid::unit(c(1,1,.13),"null"))))
for(i in 1:4) { grid::pushViewport(grid::viewport(layout.pos.row=(i+1)%/%2,layout.pos.col=(i-1)%%2+1)); grid::grid.draw(gt[[i]]); grid::popViewport() }
grid::pushViewport(grid::viewport(layout.pos.row=3,layout.pos.col=1:2)); grid::grid.draw(lg); invisible(dev.off())
}
