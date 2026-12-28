
# Run after manchester_main_tests.R (uses its objects)
met<-c("rh","rh2","temp"); q3<-function(v) quantile(v,c(.025,.975),names=FALSE)
# ---- A. planned ratio analysis (days with either mean below 1 ug/m3 left out)
r<-copy(d)[pa>=1&ref>=1]; r[,`:=`(ratio=pa/ref,lr=log(pa/ref),lref=log(ref),lR=log(R25),lR081=log(R081))]
r16<-daily(M16)[day%in%r$day]; r[,`:=`(R16=r16$S25/r16$V25)]; w<-wkdraw(r)
r2<-function(x,y) cor(x,y)^2
o<-function(x){b<-vapply(w,function(i) r2(r[[x]][i],r$ratio[i]),0);c(R2=r2(r[[x]],r$ratio),lo=q3(b)[1],hi=q3(b)[2],slope=unname(coef(lm(r$ratio~r[[x]]))[2]))}
cat("days",nrow(r),"\n"); A<-rbind(R25=o("R25"),R081=o("R081"),R16=o("R16")); print(round(A,3))
b<-vapply(w,function(i) r2(r$R081[i],r$ratio[i])-r2(r$R25[i],r$ratio[i]),0); cat("R2 change on cutting at 0.81:",r2(r$R081,r$ratio)-r2(r$R25,r$ratio),q3(b),"\n")
pr2<-function(e,y,i=seq_along(y)) 1-sum(e[i]^2)/sum((y[i]-mean(y[i]))^2)
e1<-lomo(r,r$lr,c("lref",met)); e2<-lomo(r,r$lr,c("lref",met,"lR")); e3<-lomo(r,r$lr,c("lref",met,"lR081"))
b<-vapply(w,function(i) c(pr2(e1,r$lr,i),pr2(e2,r$lr,i),pr2(e3,r$lr,i)),c(0,0,0))
B<-data.table(model=c("M1 reference, RH, temperature","M2 plus response to 2.5 um","M2 plus response to 0.81 um"),R2=c(pr2(e1,r$lr),pr2(e2,r$lr),pr2(e3,r$lr)),lo=apply(b,1,q3)[1,],hi=apply(b,1,q3)[2,],gain=c(NA,pr2(e2,r$lr)-pr2(e1,r$lr),pr2(e3,r$lr)-pr2(e1,r$lr)),glo=c(NA,q3(b[2,]-b[1,])[1],q3(b[3,]-b[1,])[1]),ghi=c(NA,q3(b[2,]-b[1,])[2],q3(b[3,]-b[1,])[2])); print(B)
cf<-function(i,x="lR") {X<-as.matrix(cbind(1,r[i,c("lref",met,x),with=FALSE]));qr.coef(qr(X),log(r$pa[i]))[6]}
cat("elasticity of PA to R25 at fixed reference and weather:",cf(1:nrow(r)),q3(vapply(w[1:2000],cf,0)),"\n")
fwrite(as.data.table(A,keep.rownames="response"),"manchester_ratio_r2.csv"); fwrite(B,"manchester_ratio_models.csv")
# ---- B. simulation: PurpleAir follows volume only; FIDAS counts carry errors that also enter the reference
D<-Dof(F1); X<-as.matrix(F1[,grep("^d[0-9]",names(F1)),with=FALSE]); s<-qsca(D)*pi/4*D^2*T5(D); v<-pi/6*D^3; br<-list(D<.3,D>=.3&D<.5,D>=.5&D<1,D>=1&D<2.5)
bd<-data.table(time=F1$time,n=F1$n); for(j in 1:4){bd[[paste0("s",j)]]<-as.vector(X[,br[[j]]]%*%s[br[[j]]]);bd[[paste0("v",j)]]<-as.vector(X[,br[[j]]]%*%v[br[[j]]])}
bd<-daily(bd)[day%in%r$day]; Sb<-as.matrix(bd[,paste0("s",1:4),with=FALSE]); Vb<-as.matrix(bd[,paste0("v",1:4),with=FALSE]); stopifnot(max(abs(rowSums(Vb)/r$V25-1))<1e-8)
fitV<-lm(log(pa)~log(V25)+rh+rh2+temp,r); fitS<-lm(log(pa)~log(S25)+rh+rh2+temp,r); n<-nrow(r); NS<-500
sim<-function(truth,err,kind){ft<-if(truth=="volume") fitV else fitS
  t(vapply(1:NS,function(z){E<-if(kind=="common") matrix(rnorm(n,0,err),n,4) else matrix(rnorm(4*n,0,err),n,4); E<-exp(E)
    S<-rowSums(Sb*E);V<-rowSums(Vb*E); k<-sample.int(n-1,1); res<-resid(ft)[(seq_len(n)+k-1)%%n+1]; pa<-exp(fitted(ft)+res)
    rf<-r$ref*V/r$V25; R<-S/V; ra<-pa/rf; q<-data.table(lref=log(rf),r[,..met],lR=log(R),a=log(S),b=log(V),mon=r$mon)
    y<-log(ra); g<-pr2(lomo(q,y,c("lref",met,"lR")),y)-pr2(lomo(q,y,c("lref",met)),y)
    X<-as.matrix(cbind(1,q[,c("lref",met,"lR"),with=FALSE])); c(r2=cor(ra,R)^2*sign(cor(ra,R)),gain=g,elas=unname(qr.coef(qr(X),log(pa))[6]),main=rm(lomo(q,log(pa),c("a",met)))-rm(lomo(q,log(pa),c("b",met))))},numeric(4)))}
set.seed(42); G<-CJ(truth=c("volume","signal"),kind=c("bands","common"),err=c(0,.05,.10,.20),sorted=FALSE)[!(kind=="common"&err==0)]
Z<-rbindlist(lapply(seq_len(nrow(G)),function(i){m<-sim(G$truth[i],G$err[i],G$kind[i]);data.table(G[i],stat=colnames(m),med=apply(m,2,median),lo=apply(m,2,quantile,.025),hi=apply(m,2,quantile,.975))}))
print(dcast(Z,truth+kind+err~stat,value.var=c("med","lo","hi"))[,lapply(.SD,function(z) if(is.numeric(z)) round(z,3) else z)]); fwrite(Z,"manchester_shared_error_simulation.csv")
# ---- C. added after the main results: which volume range predicts best, months, refitted interval
cuts<-c(.3,.35,.4,.5,.6,.7,.81,1,1.5,2,2.5); h<-data.table(time=F1$time,n=F1$n); for(cc in cuts) h[[paste0("v",cc)]]<-as.vector(X[,D<cc]%*%v[D<cc]); dv<-daily(h)[day%in%d$day]
ed<-cbind(d,dv[,paste0("v",cuts),with=FALSE]); d16<-daily(M16); ed[,`:=`(S16=d16$S25,S16081=d16$S081)]
C<-rbindlist(lapply(cuts,function(cc) cbind(cut=cc,cmp(ed,"S25",paste0("v",cc))))); print(C[,lapply(.SD,signif,4)]); fwrite(C,"manchester_volume_cutoffs.csv")
E<-rbind(cbind(test="Signal to 0.81 vs volume to 0.81 (ASCENT version)",cmp(ed,"S081","V081")),cbind(test="Signal (Eq. 16) to 0.81 vs volume to 0.81",cmp(ed,"S16081","V081")),cbind(test="Signal (Eq. 16) vs volume to 0.81",cmp(ed,"S16","V081")),cbind(test="Signal vs reference PM2.5",cmp(ed,"S25","ref")),cbind(test="Signal (Eq. 16) vs default optical model",cmp(ed,"S16","S25"))); print(E); fwrite(E,"manchester_added_comparisons.csv")
y<-log(d$pa); dd<-copy(d)[,`:=`(a=log(S25),b=log(V25))]; ea<-lomo(dd,y,c("a",met)); eb<-lomo(dd,y,c("b",met)); mm<-data.table(mon=d$mon,ea,eb)[,.(n=.N,signal=rm(ea),volume=rm(eb),meanS=mean(ea),meanV=mean(eb)),by=mon]; print(mm); cat("months with lower error for signal:",sum(mm$signal<mm$volume),"of",nrow(mm),"\n"); fwrite(mm,"manchester_errors_by_month.csv")
rf<-vapply(wkdraw(d,7)[1:1000],function(i){z<-dd[i];rm(lomo(z,log(z$pa),c("a",met)))-rm(lomo(z,log(z$pa),c("b",met)))},0); cat("refitted interval of main difference:",q3(rf),"\n")
print(coef(summary(lm(log(pa)~log(S25)+log(V25)+rh+rh2+temp,d))))

