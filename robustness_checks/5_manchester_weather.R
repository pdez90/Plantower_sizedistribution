# 5_manchester_weather.R  Check D: Manchester with both weather sources on the same days. Plan: plan.md
source("functions.R"); I <- readRDS(INPUTS); H <- copy(I$hour)[!is.na(pa)&!is.na(ref)]; H[,day:=as.integer(as.IDate(time))]
W <- H[,.(n_pa=sum(!is.na(rh_pa)&!is.na(temp_pa)),n_out=sum(!is.na(rh_out)&!is.na(temp_out)),n_both=sum(!is.na(rh_pa+temp_pa+rh_out+temp_out)),
  rp=mean(rh_pa[!is.na(rh_pa)&!is.na(temp_pa)])/100,tp=mean(temp_pa[!is.na(rh_pa)&!is.na(temp_pa)]),ro=mean(rh_out[!is.na(rh_out)&!is.na(temp_out)])/100,to=mean(temp_out[!is.na(rh_out)&!is.na(temp_out)])),by=day]
f <- function(x) sprintf("%.3f",x); out <- list()
for(n in c("Manchester441","Manchester569")) { d <- merge(I$A[[n]],W,by="day")[order(day)]
  own <- if(n=="Manchester441") d[,.(max(abs(rh-rp)),max(abs(temp-tp)))] else d[,.(max(abs(rh-ro)),max(abs(temp-to)))]; cat("\n==",n,": largest difference between the sample's own weather and the weather rebuilt here (RH as a fraction, deg C):",f(unlist(own)),"\n")
  d <- d[n_pa>=18&n_out>=18]; cat("days in sample",nrow(I$A[[n]]),"; with 18 h of both sources",nrow(d),"; weeks",uniqueN(d$wk),"; months",uniqueN(d$mon),"; range",format(as.Date(range(d$day),origin="1970-01-01")),"\n")
  cat("RH correlation",f(d[,cor(rp,ro)]),", median outdoor minus PurpleAir RH",f(d[,median(ro-rp)]),"; temperature",f(d[,cor(tp,to)]),f(d[,median(to-tp)]),"\n")
  S <- list(PurpleAir=copy(d)[,`:=`(rh=rp,temp=tp)],outdoor=copy(d)[,`:=`(rh=ro,temp=to)]); F <- folds(d); XB <- lapply(S,function(z) lapply(TERMS,function(t) desm(z,"lref",t))); XC <- lapply(S,function(z) lapply(TERMS,function(t) desm(z,"lpa",t)))
  st <- function(k) sapply(names(S),function(s) sapply(MODELS,function(m) { b <- oof(XB[[s]][[m]],d$B,F,k); cc <- exp(oof(XC[[s]][[m]],d$lref,F,k)); u <- k>0&!is.na(b); mb <- sum(k*d$B)/sum(k); e <- (cc-d$ref)[u]; w <- k[u]; c(R2_bias=1-sum(w*(d$B-b)[u]^2)/sum(k*(d$B-mb)^2),MAE=sum(w*abs(e))/sum(w),RMSE=sqrt(sum(w*e^2)/sum(w)),mean_error=sum(w*e)/sum(w)) }),simplify="array")
  e <- st(rep(1,nrow(d))); dr <- draw(d$wk); set.seed(SEED); K <- lapply(seq_len(NB),function(i) dr()); B <- simplify2array(mclapply(K,st,mc.cores=NC))
  add <- function(comp,m,fun) for(v in dimnames(e)[[1]]) { z <- fun(B,v); out[[length(out)+1]] <<- data.table(sample=n,days=nrow(d),comparison=comp,model=m,measure=v,value=fun(array(e,c(dim(e),1),c(dimnames(e),NULL)),v),lo=q95(z)[1],hi=q95(z)[2]) }
  for(m in MODELS) { for(s in names(S)) { add(paste("value,",s),m,function(a,v) a[v,m,s,]); if(m!="M1") add(paste("change from M1,",s),m,function(a,v) a[v,m,s,]-a[v,"M1",s,]) }
    add("outdoor minus PurpleAir",m,function(a,v) a[v,m,"outdoor",]-a[v,m,"PurpleAir",]); if(m!="M1") add("difference in change from M1, outdoor minus PurpleAir",m,function(a,v) (a[v,m,"outdoor",]-a[v,"M1","outdoor",])-(a[v,m,"PurpleAir",]-a[v,"M1","PurpleAir",])) } }
O <- rbindlist(out); fwrite(O,file.path(RES,"D_manchester_weather.csv")); O[,c1:=paste0(f(value)," (",f(lo),", ",f(hi),")")]; print(dcast(O,sample+comparison+model~measure,value.var="c1"))
