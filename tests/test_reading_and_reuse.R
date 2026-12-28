# Checks of ascent_purpleair/scripts/read_helpers.R (missing size bins, samples longer than an hour) and cached.R (saved files are made again when something changed).
stopifnot(file.exists("run_all.R")); suppressMessages(library(data.table)); source("ascent_purpleair/scripts/read_helpers.R"); source("ascent_purpleair/scripts/cached.R")
## size bins
d <- 12.98*10^((0:229)/128); d <- d*798.63/d[230]; one <- function(i,d,v=rep(5,length(d))) data.table(i=i,d=d,v=v)
z <- rep(5,230); z[100:120] <- 0; na <- rep(5,230); na[100] <- NA
L <- rbind(one(1,d),one(2,d,z),one(3,d,na),one(4,d[-100]),one(5,d[1:180]),one(6,d[seq(2,230,2)]),one(7,c(d,d[seq(2,230,2)]*1.001)),one(8,d[60:230]))
r <- complete_scans(L); stopifnot(identical(unique(r$i),c(1,2)),sum(r$v==0)==21)          # measured zeros stay; hours with a gap, a short range, or another grid do not
stopifnot(identical(unique(complete_scans(copy(L)[,d:=d/1000],1000)$i),c(1,2)))
dup <- d; dup[100] <- d[101]; inf <- rep(5,230); inf[50] <- Inf; neg <- d; neg[1] <- -1; gone <- d; gone[100] <- NA; off <- d; off[100] <- d[100]*1.005      # 230 rows each, but one bin is wrong
r <- complete_scans(rbind(one(1,d),one(2,dup),one(3,d,inf),one(4,neg),one(5,gone),one(6,off),one(7,rev(d)))); stopifnot(identical(unique(r$i),c(1,7)))
## samples: one 1 h record twice, one 4 h record twice, one 4 h record once
t0 <- as.POSIXct("2023-11-10",tz="UTC"); x <- data.table(id=1:5,hour=t0+3600*c(0,0,8,8,20),sample_time_min=c(60,60,240,240,240))
e <- expand_samples(x)[,.(h=as.numeric(hour-t0,units="hours")),by=id]; stopifnot(identical(e[,.(list(h)),by=id]$V1,list(0,0,8:11+0,8:11+0,20:23+0)))
## saved files
D <- tempfile(); dir.create(D); f <- file.path(D,c("x.rds","in.txt","code.R")); writeLines("1",f[2]); writeLines("a",f[3]); n <- 0
go <- function() cached(f[1],f[2],f[3],function() { n <<- n+1; readLines(f[2]) })
stopifnot(go()=="1",go()=="1",n==1); writeLines("2",f[2]); stopifnot(go()=="2",n==2); writeLines("b",f[3]); stopifnot(go()=="2",n==3); saveRDS("old",f[1]); stopifnot(go()=="2",n==4)
## the saved station-hour tables of the three ASCENT analyses, in a copy of the scripts with made-up inputs: each is made again when its own response, the curves behind it,
## a size distribution file or the sensor key changes, wherever the key lies
root <- getwd(); W <- file.path(tempfile(),"repo"); dir.create(W,recursive=TRUE); W <- normalizePath(W); g <- list.files("ascent_purpleair",pattern="[.]R$",recursive=TRUE); for(x in file.path(W,"ascent_purpleair",g)) dir.create(dirname(x),FALSE,TRUE)
stopifnot(file.copy(file.path("ascent_purpleair",g),file.path(W,"ascent_purpleair",g)),file.copy("sensor_key.R",W)); setwd(W)
for(V in c("","median_rule/","primary_v3/")) for(where in c("private","../private")) { unlink(c("private","../private"),TRUE); dir.create(where); K <- file.path(where,"sensor_key.csv"); write.csv(data.frame(code=sprintf("M%03d",1:250),station=1:250),K,row.names=FALSE)
  P <- paste0("ascent_purpleair/mechanism/",V,"scripts/"); e <- new.env(); invisible(capture.output(sys.source(paste0(P,"monitor_rules.R"),e))); setDTthreads(1); dir.create(dirname(e$MO("x")),FALSE,TRUE); unlink(e$MO("M_station_hours.rds*")); n <- 0; e$make_station_hours <- function() { n <<- n+1; n }
  dir.create("ascent_purpleair/output",FALSE); q <- file.path("ascent_purpleair/output",paste0(c("ascent_SMPS_L2","epa_88101_near","epa_88502_near","epa_RH_DP_near","epa_TEMP_near","ascent_ACSM_L2","ascent_AE33_L2","merged_hourly","purpleair_outdoor_5km_hourly"),".parquet")); for(x in q) writeLines("made up",x)
  use <- function() invisible(capture.output(e$station_hours())); use(); use(); stopifnot(n==1)
  for(x in c(paste0(P,c("response_shared.R","response_curves.R","monitor_rules.R")),"ascent_purpleair/scripts/read_helpers.R",q[1],K)) { n0 <- n; cat("\n",file=x,append=TRUE); use(); use(); if(n!=n0+1) stop("A change of ",x," was not noticed") } }
setwd(root)
cat("Reading and reuse: all checks passed\n")
