# 15_probability_check.R: counts, plus-one values and Clopper-Pearson intervals behind the joint probabilities in J_real_vs_synthetic.csv; reruns cells whose n is too small
source("./ascent_purpleair/mechanism/scripts/synthetic_purpleair.R"); N2<-20000; NC<-4
GR<-list(Rubidoux=list("Rubidoux",FALSE),`Look Rock`=list("LookRock",FALSE),`South DeKalb`=list("SouthDeKalb",FALSE),`La Casa`=list("LaCasa",FALSE),`Pooled 3`=list(SITES[1:3],FALSE),`Rubidoux, no Jul 18-30`=list("Rubidoux",TRUE),`Pooled 3, no Jul 18-30`=list(SITES[1:3],TRUE)); SG<-c(V3="V3",V1="V1",Volume="vol")
a<-fread(MO("J_real_vs_synthetic.csv"))[level=="b"&block%in%c("week","3week")&stat=="T3",.(group,truth,variant=c(week="errors persist one week",`3week`="errors persist three weeks")[block],p_reported=p_joint)]
k<-unique(fread(MO("J_station_sensitivity.csv"))[,.(group=fifelse(no_July,"Pooled 3, no Jul 18-30","Pooled 3"),truth=fifelse(truth=="vol","Volume",truth),variant="one week, own sensitivity per station",p_reported=p_joint)]); a<-rbind(a,k)
cp<-function(b,n) cbind(ifelse(b==0,0,qbeta(.025,b,n-b+1)),ifelse(b==n,1,qbeta(.975,b+1,n-b))); a[,`:=`(n=4000L,b=as.integer(round(p_reported*4000)))]; stopifnot(max(abs(a$b/a$n-a$p_reported))<1e-9); a[,c("lo","hi"):=as.data.table(cp(b,n))][,p_plus1:=(b+1)/(n+1)]
a[,sign_blocks:=mapply(function(g,v){ix<-syn_days(GR[[g]][[1]],GR[[g]][[2]]);w<-if(v%like%"three") D$week[ix]%/%3 else D$week[ix];uniqueN(paste(D$site[ix],w))},group,variant)]
a[,rerun:=b/n<.005&hi>.001]
source("./ascent_purpleair/mechanism/scripts/synthetic_test.R")
r<-which(a$rerun); res<-mclapply(r,function(i){set.seed(50000+i);sim(a$group[i],a$truth[i],a$variant[i],N2)},mc.cores=NC,mc.preschedule=FALSE); stopifnot(!sapply(res,inherits,"try-error")); res<-do.call(rbind,res); a[r,`:=`(n_rerun=N2,b_rerun=as.integer(res[,1]))]; a[,seed_rerun:=fifelse(rerun,50000L+.I,NA_integer_)]
a[,`:=`(n_final=fifelse(rerun,as.integer(N2),n),b_final=fifelse(rerun,b_rerun,b))][,p_final:=(b_final+1)/(n_final+1)][,c("lo_final","hi_final"):=as.data.table(cp(b_final,n_final))][,below_0.001_supported:=hi_final<.001][,crosses_0.05:=(p_reported<.05)!=(p_final<.05)]
fwrite(a,MO("J_probabilities_checked.csv")); print(rnd(a[order(variant,group,truth),.(variant,group,truth,blk=sign_blocks,p_reported,b,n,p1=p_plus1,lo,hi,b2=b_rerun,p_final,lo_final,hi_final,ok=below_0.001_supported,x=crosses_0.05)],5),nrows=100)
