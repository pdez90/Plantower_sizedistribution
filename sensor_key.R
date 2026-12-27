# sensor("M001") gives the PurpleAir sensor number that belongs to a code. The numbers are not published, so private/sensor_key.csv (columns code, station) is not in the repository.
sensor <- function(x) { f <- c("private/sensor_key.csv","../private/sensor_key.csv"); f <- f[file.exists(f)]; if(!length(f)) stop("This step needs private/sensor_key.csv, which is not public. See README.md, 'What can be rerun'.",call.=FALSE)
  k <- read.csv(f[1],colClasses="character"); stopifnot(x%in%k$code); k$station[match(x,k$code)] }
