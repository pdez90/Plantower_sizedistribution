# config.R: the only file with paths. Run every script from the folder ascent_optics_composition/.
PAPER <- normalizePath("..")                 # the pipeline folder, read only. The original has "../Plantower_size"
OUTD <- "output"; LOCAL <- "local_only"; CORES <- 7
suppressPackageStartupMessages({library(data.table); library(parallel)}); setDTthreads(2); options(width=200); RNGkind("L'Ecuyer-CMRG")
O <- function(f) file.path(OUTD,f); L <- function(f) file.path(LOCAL,f)
S3 <- c("Rubidoux","LookRock","SouthDeKalb"); S5 <- c(S3,"QueensCollege","Lawrenceville")
LB <- c(Rubidoux="Rubidoux",LookRock="Look Rock",SouthDeKalb="South DeKalb",QueensCollege="Queens College",Lawrenceville="Lawrenceville",Mean="Average of three")
q95 <- function(x) quantile(x,c(.025,.975),names=FALSE,na.rm=TRUE)
