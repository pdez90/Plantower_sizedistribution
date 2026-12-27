# Step 2. UK-AIR Data Selector tables, as served, one HTML file per month -> 15-minute SMPS counts and hourly CPC, ACSM and PM2.5.
suppressMessages(library(data.table)); setDTthreads(2)
tmp<-file.path(tempdir(),"uk_air"); unlink(tmp,recursive=TRUE); dir.create(tmp); untar(file.path(RAW,"uk_air_tables_as_served.tar"),exdir=tmp)
ff<-sort(list.files(tmp,"html\\.gz$",full.names=TRUE,recursive=TRUE)); stopifnot(length(ff)==25)
clean<-function(x) trimws(gsub("&lt;","<",gsub("&nbsp;"," ",gsub("<[^>]+>","",x),fixed=TRUE),fixed=TRUE))
read1<-function(f){con<-gzfile(f,"rb"); on.exit(close(con)); b<-list(); while(length(z<-readBin(con,"raw",5e7))) b[[length(b)+1]]<-z
  x<-rawToChar(do.call(c,b)); Encoding(x)<-"UTF-8"
  x<-gsub('<td colspan="2">No data</td>',"<td>No data</td><td></td>",x,fixed=TRUE)   # one wide cell stands for a missing value and its status
  lapply(strsplit(x,"<table",fixed=TRUE)[[1]],function(t){r<-strsplit(t,"</tr>",fixed=TRUE)[[1]]; r<-regmatches(r,gregexpr("<td[^>]*>.*?</td>",r,perl=TRUE)); r<-r[lengths(r)>0]; if(!length(r)) return(NULL)
    nc<-length(r[[1]]); stopifnot(all(lengths(r)>=nc))
    r<-lapply(r,function(z){if(length(z)>nc) stopifnot(clean(z[-(1:nc)]) %in% c("No data","")); z[1:nc]})   # the site pads the last row of the second table with extra "No data" cells
    m<-matrix(clean(unlist(r)),ncol=nc,byrow=TRUE); stopifnot(m[1,seq(4,nc,2)]=="Status/units")
    v<-seq(3,nc,2); o<-as.data.table(m[-1,c(1,2,v),drop=FALSE]); setnames(o,c("date","time",m[1,v]))
    st<-matrix(substr(m[-1,v+1,drop=FALSE],1,1),ncol=length(v)); list(o,st)})}
S<-list(); H<-list()
for(f in ff){t<-Filter(Negate(is.null),read1(f)); stopifnot(length(t)==3)
  q<-t[[3]][[1]]; nm<-names(q)[-(1:2)]; stopifnot(all(grepl("^Particle Count at [0-9.]+ nm$",nm))); setnames(q,nm,sub("^Particle Count at ([0-9.]+) nm$","d\\1",nm))
  q[,status:=apply(t[[3]][[2]],1,function(z) paste(unique(z[z!=""]),collapse=""))]; S[[f]]<-q
  a<-t[[1]][[1]]; b<-t[[2]][[1]]; stopifnot(identical(a$date,b$date),identical(a$time,b$time),names(a)[3:4]==c("PM2.5","Temp"),
    names(b)[3:7]==c("Total Number Concentration (CPC)","NH4-PM2.5","NO3-PM2.5","SO4-PM2.5","Organic Carbon - PM2.5"))
  H[[f]]<-cbind(setnames(a,c("date","time","pm25","temp_modelled")),setnames(b[,3:7],c("cpc","nh4","no3","so4","org")),status=apply(cbind(t[[1]][[2]],t[[2]][[2]]),1,paste,collapse=""))}
S<-rbindlist(S); H<-rbindlist(H)
fwrite(S,"uk_air_smps_15min.csv.gz"); fwrite(H,"uk_air_hourly.csv.gz")
cat("UK-AIR: 15-minute scans",nrow(S),"; hourly rows",nrow(H),"; size bins",sum(grepl("^d[0-9]",names(S))),"\n")
