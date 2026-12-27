
# Run after manchester_ratio_and_simulation.R. Added after the main results.
k<-cbind(r,bd[,c(paste0("v",1:4)),with=FALSE]); k[,`:=`(f_coarse=1-V081/V25,f1=(v4)/V25,f_small=v1/V081)]
cat("coef lR081 in M2:",coef(lm(lr~lref+rh+rh2+temp+lR081,k))["lR081"],q3(vapply(w[1:2000],function(i) cf(i,"lR081"),0)),"\n")
cat("correlations\n"); print(round(cor(k[,.(ratio,R25,R081,R16,f_coarse,f1,f_small,ref,pa,V081,rh,temp)],method="spearman")[,1:4],2))
cat("R2 ratio on coarse fraction >0.81:",r2(k$f_coarse,k$ratio)," fraction >1:",r2(k$f1,k$ratio),"\n")
s16<-d16<-daily(M16)[day%in%r$day]; R16c<-s16$S081/s16$V081; cat("Eq16 truncated: R2",r2(R16c,k$ratio),"slope",coef(lm(k$ratio~R16c))[2],"\n")
b<-vapply(w,function(i) r2(k$f_coarse[i],k$ratio[i]),0); cat("CI coarse R2",q3(b),"\n")
print(k[,.(ratio=median(ratio),R25=median(R25),R081=median(R081),coarse=median(f_coarse),pa=median(pa),ref=median(ref)),by=.(q=cut(f_coarse,quantile(f_coarse,0:4/4),include.lowest=TRUE))][order(coarse)])
# same comparison with the ASCENT-style raw diameter instead: elasticity to volume and signal separately
print(coef(summary(lm(log(pa)~log(S081)+log(V25-V081)+rh+rh2+temp,k)))[2:3,])
print(k[,.(fidasV_over_ref=quantile(V25/ref,c(.1,.5,.9)))])

