# 07_ascent_parse.R <SMPS|ACSM|Xact|AE33>: combine ASCENT Level 2 hourly files into one parquet, keep qc_outcome for filtering
suppressPackageStartupMessages(library(data.table)); source("./ascent_purpleair/scripts/stations.R")
k <- commandArgs(TRUE)[1]; fs <- list.files(file.path(OUT,"downloads/ascent_L2"),sprintf("^ASCENT_%s_.*zip$",k),full.names=TRUE)
r <- rbindlist(lapply(fs,function(f){n<-grep("csv$",unzip(f,list=TRUE)$Name,value=TRUE); stopifnot(length(n)==1)
  d<-fread(cmd=sprintf("unzip -p '%s' '%s'",f,n),colClasses=list(character="sample_datetime_UTC"),nThread=2); d[,`:=`(file=basename(f),flag=as.character(flag),comment=as.character(comment))]; d}),fill=TRUE)
r[,hour:=as.POSIXct(sample_datetime_UTC,tz="UTC",tryFormats=c("%Y-%m-%d %H:%M:%S","%Y-%m-%dT%H:%M:%SZ"))]
r[,site:=sub("ASCENT_[A-Za-z0-9]+_([A-Za-z]+)_.*","\\1",file)]
cat(k,"files",length(fs),"rows",nrow(r),"NA hour",sum(is.na(r$hour)),"minutes not :00",sum(format(r$hour,"%M")!="00",na.rm=TRUE),"dup site-hours",r[,.N,by=.(site,hour)][N>1,.N],"\n")
print(r[,.N,by=qc_outcome]); print(names(r)[1:min(40,ncol(r))])
r <- r[!is.na(hour)]; arrow::write_parquet(r,file.path(OUT,sprintf("output/ascent_%s_L2.parquet",k)))
print(r[,.(files=uniqueN(file),good=uniqueN(hour[qc_outcome==1]),first=min(hour[qc_outcome==1]),last=max(hour[qc_outcome==1])),by=site][order(site)])
if(k=="SMPS"){ g<-r[qc_outcome==1 & nchar(concentration_json)>5]; cat("good rows without a size distribution:",r[qc_outcome==1 & !(nchar(concentration_json)>5),.N],"\n"); cat(substr(g$concentration_json[1],1,300),"\n")
  print(g[,{b<-as.numeric(gsub('"','',regmatches(j<-concentration_json[.N],gregexpr('"[0-9.]+"',j))[[1]])); .(nbin=length(b),lo=min(b),hi=max(b))},by=site]) }
