
# Run after manchester_ratio_and_simulation.R. Both parts were added after the main results.
# ---- A. random daily errors in FIDAS diameters, shared by sizes and reference
lg<-seq(-.7,.7,by=.05); sg<-lapply(lg,function(z) daily(mets(F1,T5,exp(z)))[day%in%r$day])
LS<-sapply(sg,function(x) log(x$S25)); LV<-sapply(sg,function(x) log(x$V25)); i0<-which.min(abs(lg))
pick<-function(L,z){z<-pmax(pmin(z,.69),-.69);k<-findInterval(z,lg);f<-(z-lg[k])/.05;j<-seq_along(z);L[cbind(j,k)]*(1-f)+L[cbind(j,k+1)]*f}
simD<-function(truth,err){ft<-if(truth=="volume") fitV else fitS
  t(vapply(1:500,function(q){z<-rnorm(n,0,err);a<-pick(LS,z);b<-pick(LV,z);k<-sample.int(n-1,1);res<-resid(ft)[(seq_len(n)+k-1)%%n+1];lp<-fitted(ft)+res
    lrf<-log(r$ref)+b-LV[,i0];ra<-exp(lp-lrf);R<-exp(a-b);u<-data.table(lref=lrf,r[,..met],lR=a-b,a,b,mon=r$mon)
    X<-as.matrix(cbind(1,u[,c("lref",met,"lR"),with=FALSE]))
    c(r2=cor(ra,R)^2*sign(cor(ra,R)),elas=unname(qr.coef(qr(X),lp)[6]),main=rm(lomo(u,lp,c("a",met)))-rm(lomo(u,lp,c("b",met))))},numeric(3)))}
set.seed(43); H<-CJ(truth=c("volume","signal"),err=c(.05,.10,.20),sorted=FALSE)
ZD<-rbindlist(lapply(1:nrow(H),function(i){m<-simD(H$truth[i],H$err[i]);data.table(H[i],stat=colnames(m),med=apply(m,2,median),lo=apply(m,2,quantile,.025),hi=apply(m,2,quantile,.975))})); print(ZD); fwrite(ZD,"manchester_sizing_error_simulation.csv")
# ---- B. which single size band tracks the PurpleAir
ed2<-c(.15,.2,.25,.3,.35,.4,.5,.6,.7,.81,1,1.3,1.7,2.5); hb<-data.table(time=F1$time,n=F1$n); for(j in 1:13){k<-D>=ed2[j]&D<ed2[j+1];hb[[paste0("b",j)]]<-as.vector(X[,k,drop=FALSE]%*%v[k])}
db<-daily(hb); stopifnot(all(db$day==d$day)); print(sapply(db[,paste0("b",1:13),with=FALSE],function(x) sum(x<=0)))
BD<-rbindlist(lapply(1:13,function(j){z<-copy(db);z[,q:=log(pmax(get(paste0("b",j)),1e-6))];e<-lomo(z,log(z$pa),c("q",met));bt<-vapply(wkdraw(z)[1:2000],function(i) pr2(e,log(z$pa),i),0)
  sj<-D>=ed2[j]&D<ed2[j+1]; data.table(from=ed2[j],to=ed2[j+1],R2=pr2(e,log(z$pa)),lo=q3(bt)[1],hi=q3(bt)[2],signal_share=median(daily(data.table(time=F1$time,n=F1$n,u=as.vector(X[,sj,drop=FALSE]%*%s[sj])))$u/d$S25),volume_share=median(db[[paste0("b",j)]]/d$V25))})); print(BD); fwrite(BD,"manchester_size_bands.csv")
print(round(cor(log(as.matrix(db[,.(pa,ref,b1,b2,b3,b5,b6,b8,b10,b13)]))),2))

