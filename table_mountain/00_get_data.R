# Downloads the Table Mountain files of Ouimette et al. (2022) from Zenodo (record 5764982, CC BY 4.0), if they are not there yet, and checks them against the MD5 sums that Zenodo lists.
# Usage, from the main folder: Rscript table_mountain/00_get_data.R [folder]. Without a folder it uses the one in config.R. Not part of run_all.R, like the other downloads.
a <- commandArgs(TRUE); D <- if(length(a)) a[1] else { source("config.R"); RAW$table_mountain }; dir.create(D,FALSE,TRUE); options(timeout=600)
r <- jsonlite::fromJSON("https://zenodo.org/api/records/5764982")$files
for(k in c("bos_dmps.csv","bos_neph_and_ambient.csv","bos_pa.csv","README.TXT")) { i <- match(k,r$key); stopifnot(!is.na(i)); f <- file.path(D,k); if(!file.exists(f)) download.file(paste0("https://zenodo.org/records/5764982/files/",k,"?download=1"),f,mode="wb",quiet=TRUE)
  ok <- identical(unname(tools::md5sum(f)),sub("^md5:","",r$checksum[i])); cat(k,file.size(f),"bytes, MD5",if(ok) "agrees" else "DIFFERS","\n"); if(!ok) stop("wrong file: ",k) }
