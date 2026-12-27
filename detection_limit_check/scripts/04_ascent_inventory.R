# 04_ascent_inventory.R: hours at each ASCENT station with both PurpleAir particle counts and valid size data. Counts exist only in quarterly 3-hour snapshots.
# Written for the pipeline; the original inventory was made without a saved script. Writes counts of hours only, no sensor numbers.
suppressPackageStartupMessages(library(data.table)); P <- ".."; k <- as.data.table(readRDS(file.path(P,"ascent_purpleair/mechanism/primary_v3/output/kept_monitor_hours.rds"))); id <- unique(k[,.(site,station)])
s <- as.data.table(readRDS(file.path(P,"ascent_purpleair/mechanism/output/M_station_hours.rds")))[size_ok==TRUE,.(site,hour=as.numeric(hour))]
f <- list.files(file.path(P,"inputs/PurpleAir_EPA/pms_version/rsig/raw"),"_CONUS_0_3_um_count_a.*txt.gz$",full.names=TRUE)
a <- rbindlist(lapply(f,function(x) { z <- fread(x,sep="\t",quote="",select=c(1,5,7),col.names=c("t","station","v"),colClasses=list(character=c(1,5))); z[station%in%id$station] })); a[,hour:=as.numeric(as.POSIXct(substr(t,1,13),format="%Y-%m-%dT%H",tz="UTC"))]; a <- a[is.finite(suppressWarnings(as.numeric(v)))]
m <- merge(unique(merge(a,id,by="station")[,.(site,hour)]),s,by=c("site","hour")); r <- merge(unique(id[site!="LaCasa",.(station=site)]),m[,.(matched_count_hours=.N,dates=uniqueN(floor(hour/86400))),by=.(station=site)],by="station",all.x=TRUE); r[is.na(matched_count_hours),`:=`(matched_count_hours=0L,dates=0L)]
fwrite(r[order(-matched_count_hours)],"output/0_ascent_inventory.csv"); print(r[order(-matched_count_hours)])
