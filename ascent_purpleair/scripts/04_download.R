# 04_download.R <ascent|epa>: public files only, no login. Skips files already present.
library(curl); OUT <- "./ascent_purpleair"; k <- commandArgs(TRUE)[1]
if (k=="ascent") {
  u <- unlist(lapply(c("d389501","d389502","d389503","d389504"), function(d) {
    h <- paste(readLines("data_sources/ascent_files.csv"),collapse=" "); h <- paste(grep(d,strsplit(h,"https://")[[1]],value=TRUE),collapse=" ")
    f <- unique(regmatches(h,gregexpr("ASCENT_[A-Za-z0-9]+_[A-Za-z0-9]+_[0-9-]+_[0-9-]+_L2\\.zip",h))[[1]])
    sprintf("https://data.gdex.ucar.edu/%s/L2/%s",d,f)})); dd <- "ascent_L2"; nc <- 6
} else { u <- as.vector(outer(c("88101","88502","TEMP","RH_DP"),2022:2025,function(p,y) sprintf("https://aqs.epa.gov/aqsweb/airdata/hourly_%s_%d.zip",p,y))); dd <- "epa_aqs"; nc <- 3 }
dir.create(file.path(OUT,"downloads",dd),FALSE); dest <- file.path(OUT,"downloads",dd,basename(u))
ok <- function(f) file.exists(f) && file.size(f)>0 && !inherits(try(suppressWarnings(utils::unzip(f,list=TRUE)),silent=TRUE),"try-error")
for (try_n in 1:3) { todo <- !vapply(dest,ok,TRUE); if(!any(todo)) break
  r <- multi_download(u[todo],dest[todo],progress=FALSE,multiplex=FALSE,multi_timeout=1500); print(table(r$status_code,useNA="a")) }
todo <- !vapply(dest,ok,TRUE); cat(k,"wanted",length(u),"failed",sum(todo),"\n"); print(basename(u[todo])); cat("DONE\n")
