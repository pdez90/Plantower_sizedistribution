# 02_ascent_instrument_settings.R
# Reads the settings listed in the .txt file inside each ASCENT SMPS zip: one row per monthly file and attribute. Input of 50_scan_settings_and_fire.R.
# The first version of this table was made by a step that was not saved. No random numbers. Run: Rscript R/02_ascent_instrument_settings.R
suppressPackageStartupMessages(library(data.table)); D <- "ascent_purpleair/downloads/ascent_L2"; ST <- c("Rubidoux","LookRock","SouthDeKalb","LaCasa","QueensCollege","Lawrenceville","LosAngeles")
z <- list.files(D,"^ASCENT_SMPS_.*zip$",full.names=TRUE); z <- z[sub("^ASCENT_SMPS_([A-Za-z]+)_.*","\\1",basename(z))%in%ST]
one <- function(f) { n <- grep("txt$",unzip(f,list=TRUE)$Name,value=TRUE); stopifnot(length(n)==1); k <- unz(f,n,encoding="UTF-8"); t <- readLines(k,warn=FALSE); close(k); t <- sub("\r$","",t)
  sec <- function(h) { i <- grep(paste0("^",h,"$"),trimws(t)); if(!length(i)) return(""); j <- i+1; while(j<=length(t)&&nzchar(trimws(t[j]))) j <- j+1; paste(trimws(t[seq(i+1,length.out=j-i-1)]),collapse=" ") }
  a <- data.table(attribute=c("Instrument (header)","ASCENT Data Processing Version","Data Processing Details"),value=c(trimws(sub("^Instrument:","",grep("^Instrument:",t,value=TRUE)[1])),sec("ASCENT Data Processing Version"),sec("Data Processing Details")),effective_utc="")
  m <- t[-seq_len(grep("^Instrument metadata",t)[1])]; m <- m[grepl(":",m)&!grepl("^\\(Parameter",m)]; e <- "[ \t]+([0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8})[ \t]*$"; dt <- fifelse(grepl(e,m),sub(paste0("^.*",e),"\\1",m),""); m <- sub(e,"",m)
  cut <- regexpr("(:[ \t]|:$)",m); b <- data.table(attribute=trimws(fifelse(cut>0,substr(m,1,cut-1),m)),value=trimws(fifelse(cut>0,substring(m,cut+1),"")),effective_utc=dt)
  cbind(station=sub("^ASCENT_SMPS_([A-Za-z]+)_.*","\\1",basename(f)),month=sub("^ASCENT_SMPS_[A-Za-z]+_([0-9]{4}-[0-9]{2}).*","\\1",basename(f)),rbind(a,b),file=n) }
o <- rbindlist(lapply(z,one)); dir.create("work",FALSE); fwrite(o,"work/ascent_smps_settings.csv"); cat("files",length(z)," rows",nrow(o),"\n")
