# Step 5. ASCENT station-days with the optical response limited to the UK size range (LO to HI). Uses qsca, TF, LO, HI from step 3.
# Reads two outputs of the main pipeline if ASCENT_PIPELINE points to its folder, and saves ascent_tables/ascent_daily.csv. Otherwise uses the saved table.
# ascent_daily.csv has the corrected humidity at Look Rock and Rubidoux; ascent_daily_first_humidity.csv keeps the first version, for the comparison in step 6.
AP<-Sys.getenv("ASCENT_PIPELINE",""); AF<-"ascent_tables/ascent_daily.csv"
if(nzchar(AP)){D<-fread(file.path(AP,"aim1_composition/output/connect_days.csv")); Z<-readRDS(file.path(AP,"ascent_purpleair/mechanism/primary_v3/output/K3_size_bins_all_hours.rds")); OFF<-c(Rubidoux=-8,LookRock=-5,SouthDeKalb=-5)
  R5<-rbindlist(lapply(names(OFF),function(s){z<-Z[[s]]; day<-as.integer(as.Date(z$hour+3600*OFF[[s]],tz="UTC")); f<-function(k,nm){d<-z$um[k]; q<-pi/4*d^2*qsca(d); v<-as.vector(z$N[,k]%*%(pi/6*d^3)); o<-lapply(TF,function(g) as.vector(z$N[,k]%*%(q*g(d)))/v); names(o)<-paste0(nm,names(TF)); o}
    x<-data.table(site=s,day=day); x<-cbind(x,as.data.table(f(z$um<.8,"full_")),as.data.table(f(z$um>=LO&z$um<=HI,"R_"))); x[,c(.(hr=.N),lapply(.SD,mean,na.rm=TRUE)),by=.(site,day)]}))
  D<-merge(D[,.(site,day,mon,wk=week,pa,ref,rh,temp=tc,sulf=s_so4,nitr=s_no3,V3)],R5,by=c("site","day")); cat("\n== 8. ASCENT days",nrow(D),"; check of the full-range response against the pipeline: largest log difference",signif(max(abs(log(D$full_fig5)-D$V3)),2),"median",signif(median(abs(log(D$full_fig5)-D$V3)),2),"\n")
  dir.create("ascent_tables",showWarnings=FALSE); fwrite(D[,c("site","day","mon","wk","pa","ref","rh","temp","sulf","nitr",RN),with=FALSE],AF)
  # the same table with the humidity as first reported, from ascent_purpleair/scripts/humidity_scenarios.R
  H0<-fread(file.path(AP,"ascent_purpleair/output/daily_rh_reported.csv")); D0<-copy(D); D0[H0,rh:=i.rh_reported,on=.(site,day)]; fwrite(D0[,c("site","day","mon","wk","pa","ref","rh","temp","sulf","nitr",RN),with=FALSE],"ascent_tables/ascent_daily_first_humidity.csv")}
AS<-fread(AF); AS[,`:=`(rh2=rh^2,lpa=log(pa),lref=log(ref))]; print(AS[,.N,by=site])
