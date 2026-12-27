# config.R: the only file with paths. Run every script from the folder detection_limit_check/.
PAPER <- normalizePath(".."); local({ source("../config.R",local=TRUE); JPL <<- normalizePath(file.path("..",RAW$jpl)) }); RAN <- file.path(PAPER,"R_analysis")   # JPL folder: set in config.R of the pipeline; read only
CORES <- 7; B <- 1000; NSIM <- 500; suppressPackageStartupMessages({library(data.table); library(parallel)}); options(width=180); invisible(Sys.setlocale("LC_TIME","C")); RNGkind("L'Ecuyer-CMRG")
DC <- round(seq(.20,.40,.01),2); q95 <- function(x) quantile(x,c(.025,.975),names=FALSE)
