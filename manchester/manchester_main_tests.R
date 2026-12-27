source("manchester_shared_main.R")   # loaders, optics, response, mets(), daily(), lomo(), wkdraw(), cmp()
cmp<-function(d,A,B,ex=NULL,y=log(d$pa)){met<-c("rh","rh2","temp",ex);dd<-copy(d);dd[,`:=`(a=log(get(A)),b=log(get(B)))]
  ea<-lomo(dd,y,c("a",met));eb<-lomo(dd,y,c("b",met));w<-wkdraw(d);bt<-vapply(w,function(i) rm(ea[i])-rm(eb[i]),0)
  data.table(days=nrow(d),months=uniqueN(d$mon),rmse_A=rm(ea),rmse_B=rm(eb),diff=rm(ea)-rm(eb),lo=quantile(bt,.025),hi=quantile(bt,.975),R2_A=1-sum(ea^2)/sum((y-mean(y))^2),R2_B=1-sum(eb^2)/sum((y-mean(y))^2))}
M<-mets(F1); d<-daily(M); d[,`:=`(R25=S25/V25,R081=S081/V081)]
cat("days",nrow(d),"weeks",uniqueN(d$wk),range(as.character(d$day)),"min pa",min(d$pa),"days pa<1:",sum(d$pa<1),"ref<1:",sum(d$ref<1),"\n")
print(d[,.(pa=quantile(pa),ref=quantile(ref),ratio=quantile(pa/ref),R=quantile(R25),V=quantile(V25),coarse=quantile(1-V081/V25),sigcoarse=quantile(1-S081/S25))])
res<-list(); add<-function(n,...) res[[n]]<<-cbind(test=n,cmp(...))
add("MAIN signal vs volume",d,"S25","V25")
add("LIMIT signal to 0.81 vs signal to 2.5",d,"S081","S25"); add("LIMIT signal to 0.81 vs volume",d,"S081","V25")
M16<-mets(F1,T16);add("Equation 16",daily(M16),"S25","V25")
for(s in c(.8,.9,1.1,1.2)) add(paste("Diameters x",s),daily(mets(F1,T5,s)),"S25","V25")
add("Suspect flags included",daily(mets(Fa)),"S25","V25")
add("PA1 and PA6 only",daily(M,"pa_1_6"),"S25","V25"); add("Linear time trend",d,"S25","V25","yr")
# SMPS below 0.20 um in the 12 agreeing months: counts = dN/dlogD /64
Ds<-Dof(S1)/1000; Xs<-as.matrix(S1[,grep("^d[0-9]",names(S1)),with=FALSE])/64; k<-Ds<.2
sm<-data.table(time=S1$time,n2=S1$n,sS=as.vector(Xs[,k]%*%(qsca(Ds[k])*pi/4*Ds[k]^2*T5(Ds[k]))),sV=as.vector(Xs[,k]%*%(pi/6*Ds[k]^3)))[n2>=9][,n2:=NULL]
Fb<-copy(F1); for(cc in grep("^d[0-9]",names(Fb),value=TRUE)) if(as.numeric(sub("d","",cc))<.2) set(Fb,j=cc,value=0)
dj<-daily(mets(Fb),extra=sm); dj[,`:=`(S25=S25+sS,V25=V25+sV)]; okm<-c(format(seq(as.Date("2019-12-01"),as.Date("2020-08-01"),"month"),"%Y-%m"),"2021-02","2021-03","2021-04")
add("SMPS below 0.20 um, 12 months",dj[mon%in%okm],"S25","V25"); add("FIDAS only, same 230-day period",d[day%in%dj[mon%in%okm]$day],"S25","V25")
P<-rbindlist(res); print(P[,lapply(.SD,function(z) if(is.numeric(z)) signif(z,4) else z)])
fwrite(P,"manchester_model_comparisons.csv"); fwrite(d,"manchester_daily_analysis.csv")
cat("coef of ln signal in full fit:\n"); print(summary(lm(log(pa)~log(S25)+rh+rh2+temp,d))$coef); print(summary(lm(log(pa)~log(V25)+rh+rh2+temp,d))$coef)
cat("cor lnS,lnV",cor(log(d$S25),log(d$V25)),"\n")
