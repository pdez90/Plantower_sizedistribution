# 04b: fetch the remaining ASCENT files one at a time (the server refuses many parallel connections)
library(curl); OUT <- "./ascent_purpleair"
u <- unlist(lapply(c("d389504","d389502","d389503","d389501"), function(d) {
  h <- paste(readLines("data_sources/ascent_files.csv"),collapse=" "); h <- paste(grep(d,strsplit(h,"https://")[[1]],value=TRUE),collapse=" ")
  sprintf("https://data.gdex.ucar.edu/%s/L2/%s",d,unique(regmatches(h,gregexpr("ASCENT_[A-Za-z0-9]+_[A-Za-z0-9]+_[0-9-]+_[0-9-]+_L2\\.zip",h))[[1]]))}))
dest <- file.path(OUT,"downloads/ascent_L2",basename(u))
ok <- function(f) file.exists(f) && file.size(f)>500 && !inherits(try(suppressWarnings(utils::unzip(f,list=TRUE)),silent=TRUE),"try-error")
for (p in 1:3) for (i in which(!vapply(dest,ok,TRUE))) { r <- try(curl_download(u[i],dest[i],quiet=TRUE),silent=TRUE)
  if (inherits(r,"try-error")) { cat(basename(u[i]),conditionMessage(attr(r,"condition")),"\n"); Sys.sleep(1) } }
bad <- !vapply(dest,ok,TRUE); cat("wanted",length(u),"failed",sum(bad),"\n"); print(basename(u[bad])); cat("DONE\n")
