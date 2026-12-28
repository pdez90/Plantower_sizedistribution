# Checks of ascent_purpleair/scripts/read_helpers.R (missing size bins, samples longer than an hour) and cached.R (saved files are made again when something changed).
stopifnot(file.exists("run_all.R")); suppressMessages(library(data.table)); source("ascent_purpleair/scripts/read_helpers.R"); source("ascent_purpleair/scripts/cached.R")
## size bins
d <- 12.98*10^((0:229)/128); d <- d*798.63/d[230]; one <- function(i,d,v=rep(5,length(d))) data.table(i=i,d=d,v=v)
z <- rep(5,230); z[100:120] <- 0; na <- rep(5,230); na[100] <- NA
L <- rbind(one(1,d),one(2,d,z),one(3,d,na),one(4,d[-100]),one(5,d[1:180]),one(6,d[seq(2,230,2)]),one(7,c(d,d[seq(2,230,2)]*1.001)),one(8,d[60:230]))
r <- complete_scans(L); stopifnot(identical(unique(r$i),c(1,2)),sum(r$v==0)==21)          # measured zeros stay; hours with a gap, a short range, or another grid do not
stopifnot(identical(unique(complete_scans(copy(L)[,d:=d/1000],1000)$i),c(1,2)))
## samples: one 1 h record twice, one 4 h record twice, one 4 h record once
t0 <- as.POSIXct("2023-11-10",tz="UTC"); x <- data.table(id=1:5,hour=t0+3600*c(0,0,8,8,20),sample_time_min=c(60,60,240,240,240))
e <- expand_samples(x)[,.(h=as.numeric(hour-t0,units="hours")),by=id]; stopifnot(identical(e[,.(list(h)),by=id]$V1,list(0,0,8:11+0,8:11+0,20:23+0)))
## saved files
D <- tempfile(); dir.create(D); f <- file.path(D,c("x.rds","in.txt","code.R")); writeLines("1",f[2]); writeLines("a",f[3]); n <- 0
go <- function() cached(f[1],f[2],f[3],function() { n <<- n+1; readLines(f[2]) })
stopifnot(go()=="1",go()=="1",n==1); writeLines("2",f[2]); stopifnot(go()=="2",n==2); writeLines("b",f[3]); stopifnot(go()=="2",n==3); saveRDS("old",f[1]); stopifnot(go()=="2",n==4)
cat("Reading and reuse: all checks passed\n")
