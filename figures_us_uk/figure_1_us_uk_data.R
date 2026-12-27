# Tables behind Figure 1 with US and UK locations. Only summaries are written, no daily or hourly sensor values.
# Run: Rscript figure_1_us_uk_data.R <main pipeline folder> <London folder> <output folder>
# The main pipeline must have been run (it needs the PurpleAir data). The London folder must hold the results of its steps 1 and 2.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
a <- commandArgs(TRUE); PIPE <- normalizePath(a[1]); LON <- normalizePath(a[2]); OUT <- normalizePath(a[3])
nothing <- function(...) invisible(NULL)
ev <- function(txt,e) eval(parse(text=txt),e)

## ASCENT: the days, hours and distributions of figure1_sites.R
setwd(PIPE); u <- new.env(); u$fwrite <- nothing; u$ggsave <- nothing
sink(nullfile()); ev(readLines("aim1_composition/figure1_sites.R"),u); sink()
B1 <- u$o[,.(site,q05,q25,q50,q75,q95,n,low)]; C1 <- dcast(u$S,site~variable,value.var="value")[,.(site,Organics,Sulfate,Nitrate)]
um <- u$um; d1 <- u$d1[,.(site,day,d=um[k],dV)]

## UK: the days and hours of the London scripts (steps 3 and 4), with the monitors' own humidity and temperature at both sites
setwd(LON); k <- new.env(); k$fwrite <- nothing; k$MANCHESTER <- "../manchester"
s3 <- readLines("3_london_test.R"); s4 <- readLines("4_london_composition_calibration.R")
i1 <- grep("== 4. Main test",s3,fixed=TRUE)[1]; i2 <- grep("^MA<-fread",s3); i3 <- grep("^S1<-gz",s3); i4 <- grep("^M4d<-",s4); stopifnot(lengths(list(i1,i2,i3,i4))==1)
sink(nullfile()); ev(s3[1:(i1-1)],k); ev(s3[i2:i3],k); ev(s4[1:i4],k); sink()
uk <- rbind(k$L4[,.(site="London",day,pa,ref,org,so4,no3,sulf,nitr)],k$M4d[,.(site="Manchester",day,pa,ref,org,so4,no3,sulf,nitr)])
stopifnot(uk[site=="London",.N]==417,uk[site=="Manchester",.N]==441)
B2 <- uk[,.(q05=quantile(pa/ref,.05),q25=quantile(pa/ref,.25),q50=median(pa/ref),q75=quantile(pa/ref,.75),q95=quantile(pa/ref,.95),n=.N,low=mean(pa/ref<1)),by=site]
C2 <- uk[,.(Organics=mean(1-sulf-nitr),Sulfate=mean(sulf),Nitrate=mean(nitr)),by=site]
# hours with PurpleAir, reference, humidity and temperature on those days; dN times D^3 (constant bin width in log D)
vol <- function(air,time,X,D,s) { h <- air[complete.cases(air[,.(pa_med,ref,rh,temp)]),.(time)]; h[,day:=as.IDate(time)]; h <- h[day%in%uk[site==s]$day]; j <- match(h$time,time); h <- h[!is.na(j)]; j <- j[!is.na(j)]
  m <- rowsum(sweep(X[j,],2,D^3,"*"),as.integer(h$day))/as.vector(table(as.integer(h$day))); data.table(site=s,day=rep(as.integer(rownames(m)),ncol(m)),d=rep(D,each=nrow(m)),dV=as.vector(m)) }
d2 <- rbind(vol(k$A,k$HL$time,k$XL,k$DL,"London"),vol(k$MA,k$S1$time,k$XM,k$DM,"Manchester"))

## Shape of the volume distribution. Each instrument's bins are averaged within the 32 sizes per decade of the London
## instrument, and each day is divided by its own volume between 0.0166 and 0.604 um, the range all five instruments measured.
G <- k$DL; dl <- diff(log10(range(G)))/(length(G)-1)
z <- rbind(d1,d2); z[,i:=as.integer(round((log10(d)-log10(G[1]))/dl))+1L]; z <- z[i>=1&i<=length(G),.(dV=mean(dV)),by=.(site,day,i)]
stopifnot(z[,.N,by=.(site,day)][,all(N==length(G))])
sh <- z[,.(d=G[i],s=dV/(sum(dV)*dl)),by=.(site,day)]
D <- sh[,.(med=median(s),lo=quantile(s,.25),hi=quantile(s,.75),n=.N),by=.(site,d)][d>=.05]
fwrite(rbind(B1,B2),file.path(OUT,"panel_b.csv")); fwrite(rbind(C1,C2),file.path(OUT,"panel_c.csv")); fwrite(D,file.path(OUT,"panel_d.csv"))
print(rbind(B1,B2)); print(rbind(C1,C2)); print(D[,.(peak_um=d[which.max(med)],n=n[1]),by=site])
