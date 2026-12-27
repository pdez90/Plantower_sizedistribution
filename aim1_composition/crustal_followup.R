# crustal_followup.R   EXPLORATORY: written after crustal_elements.R was seen. Uses its saved tables. Writes output/el_F_* only.
#  1. At JPL, where larger particles were measured, is a shortfall in volume below 0.81 um (the ASCENT stand-in) a good measure of the volume above it?
#  2. At ASCENT, do the elements flag the shortfall once black carbon (local combustion) is held fixed?
suppressPackageStartupMessages(library(data.table)); set.seed(12); options(width=200); O <- function(f) file.path("./aim1_composition/output",f)
q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE); lg <- function(v) log(pmax(v,min(v[v>0],na.rm=TRUE)/2)); sp <- function(x,y) cor(x,y,method="spearman")
auc <- function(x,y) { r <- rank(x); n <- sum(y); (sum(r[y])-n*(n+1)/2)/(n*sum(!y)) }
pr <- function(y,x,M) { a <- lm.fit(M,y)$residuals; b <- lm.fit(M,x)$residuals; c(rho=sp(a,b),AUC=auc(b,a>=quantile(a,.75))) }
ci <- function(d,f,B=2000) { w <- split(seq_len(nrow(d)),d$week); e <- f(d); b <- replicate(B,f(d[unlist(w[sample(length(w),replace=TRUE)])])); q <- apply(b,1,q95); data.table(measure=names(e),est=round(e,2),lo=round(q[1,],2),hi=round(q[2,],2)) }
j <- fread(O("el_C_jpl_days.csv")); j[,vsub:=v081/share081*(1-share081)]; j <- j[complete.cases(j[,.(vsub,ref,g25,rh,Ca,Ti,Fe,Soil,share081)])]; cat("JPL filters",nrow(j),"\n")
base <- function(d,p="ref") cbind(1,log(d[[p]]),d$rh)
cat("\n== JPL: shortfall in volume below 0.81 um given filter PM2.5 and humidity, against the measured share above 0.81 um\n"); print(ci(j,function(d) { s <- -lm.fit(base(d),log(d$vsub))$residuals; c(rho=sp(s,d$share081),AUC=auc(s,d$share081>=quantile(d$share081,.75))) }))
cat("\n== JPL: shortfall, given filter PM2.5 and humidity, against each element (the same test as at ASCENT)\n"); print(rbindlist(lapply(c("Ca","Ti","Fe","CFT","Soil"),function(e) cbind(element=e,ci(j,function(d) pr(-log(d$vsub),lg(d[[e]]),base(d)))))))
cat("\n== JPL: measured share above 0.81 um against each element, given FILTER PM2.5 and humidity\n"); print(rbindlist(lapply(c("Ca","Ti","Fe","CFT","Soil"),function(e) cbind(element=e,ci(j,function(d) pr(d$share081,lg(d[[e]]),base(d)))))))
b <- fread(O("el_B_days.csv"))[is.finite(BC)&BC>0&is.finite(Ca)&is.finite(Ti)&is.finite(Fe)]
F <- rbindlist(lapply(unique(b$site),function(s) { d <- b[site==s]; rbindlist(lapply(c("Ca","Ti","Fe","CFT"),function(e) cbind(site=s,days=nrow(d),element=e,ci(d,function(z) pr(-log(z$V),lg(z[[e]]),cbind(1,log(z$ref),z$rh,log(z$BC))))))) })); F[,cell:=sprintf("%+.2f (%+.2f, %+.2f)",est,lo,hi)]
cat("\n== ASCENT: shortfall against each element, given reference PM2.5, humidity and black carbon\n"); print(dcast(F,site+days+measure~factor(element,c("Ca","Ti","Fe","CFT")),value.var="cell")); fwrite(F,O("el_F_ascent_given_bc.csv"))
cat("\n== JPL Ca, Ti, Fe as % of PM2.5 beside ASCENT (medians)\n"); print(rbind(j[,.(site="JPL",Ca=median(Ca/10/ref),Ti=median(Ti/10/ref),Fe=median(Fe/10/ref))],b[,.(Ca=median(Ca/10/ref),Ti=median(Ti/10/ref),Fe=median(Fe/10/ref)),by=site])[,lapply(.SD,function(v) if(is.numeric(v)) round(v,3) else v)]); cat("\nDONE\n")
