# cached.R: a saved intermediate file is used again only if nothing it was made from has changed.
# cached(file, inputs, code, make): returns the saved object if the checksums of the input files, of the scripts and of the saved file itself are those written beside it
# (<file>.key). Otherwise it runs make(), saves the result and writes the new checksums.
cached <- function(file,inputs,code,make) {
  f <- c(inputs,code); stopifnot(file.exists(f)); key <- paste(unname(tools::md5sum(f)),f); kf <- paste0(file,".key")
  if(file.exists(file)&&file.exists(kf)&&identical(readLines(kf),c(key,paste(unname(tools::md5sum(file)),"result")))) { cat("Used again, inputs and code unchanged:",basename(file),"\n"); return(readRDS(file)) }
  unlink(kf); x <- make(); saveRDS(x,file); writeLines(c(key,paste(unname(tools::md5sum(file)),"result")),kf); cat("Made from its inputs:",basename(file),"\n"); x }
