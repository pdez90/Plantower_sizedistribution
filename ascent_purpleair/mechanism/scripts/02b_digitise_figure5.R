library(png); source("./ascent_purpleair/scripts/size_helpers.R"); a<-readPNG(list.files(pattern="^f6")[1]);r<-a[,,1];g<-a[,,2];b<-a[,,3];mg<-which(r>.6&g<.45&b>.3&b<.75,arr.ind=TRUE);mg<-mg[mg[,2]<1420,]
x<-10^(-1+(mg[,2]-556.5)/(1236-556.5)); y<-(1108-mg[,1])/208.9; k<-tapply(y,mg[,2],median); X<-tapply(x,mg[,2],mean)
ide<-function(D) sapply(D,function(d) q_sca(pi*d/LAMBDA,1.51+0i)*pi/4*d^2/(pi/6*d^3)/1.7)
D<-c(.215,.22,.23,.24,.25,.26,.27,.28,.29,.30,.32,.35,.4,.5,.6,.7,.8); e<-approx(X,k,D)$y; print(data.frame(D,fig5=round(e,2),ideal=round(ide(D),2),frac=round(e/ide(D),2),eq16=round(sizing_eff(D),2)))
