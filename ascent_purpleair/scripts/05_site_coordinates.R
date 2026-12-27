# 05: read coordinates from ASCENT's own metadata (.txt in each AE33 zip) and compare with the supplied list
source("./ascent_purpleair/scripts/stations.R")
fs <- list.files(file.path(OUT,"downloads/ascent_L2"),"AE33.*zip$",full.names=TRUE)
m <- do.call(rbind,lapply(fs,function(f){n<-unzip(f,list=TRUE)$Name; t<-readLines(unz(f,grep("txt$",n,value=TRUE)[1]),warn=FALSE); closeAllConnections()
  x<-as.numeric(regmatches(g<-grep("^Coordinates",t,value=TRUE),gregexpr("-?[0-9.]+",g))[[1]]); data.frame(site=sub(".*AE33_([A-Za-z]+)_.*","\\1",basename(f)),mlon=x[1],mlat=x[2])}))
m <- unique(m); s <- merge(stations,m,by="site",all=TRUE); s$diff_m <- round(hav(s$lat,s$lon,s$mlat,s$mlon)); print(s[,c("site","lat","lon","mlat","mlon","diff_m")])
write.csv(m,file.path(OUT,"output/ascent_site_coordinates.csv"),row.names=FALSE)
