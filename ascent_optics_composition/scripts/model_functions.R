# model_functions.R: inputs and functions shared by 03_models.R and 06_added_checks.R.
source("scripts/config.R"); source("scripts/optics.R"); X <- readRDS(L("hours.rds")); z <- X$z; N <- X$N; um <- X$um
source(file.path(PAPER,"ascent_purpleair/scripts/cached.R")); U <- cached(lut_file,character(0),"scripts/optics.R",make_lut)
ok <- !is.na(z$bc)&!is.na(z$ebc660)&!is.na(z$org); cat("hours",nrow(z),"with composition and AE33",sum(ok),"\n"); z <- z[ok]; N <- N[ok,]
source(file.path(PAPER,"ascent_purpleair/mechanism/primary_v3/scripts/scan_diameter.R")); um_c <- scan_true(um)     # section P: diameters after the scan correction
V <- volumes(z$so4,z$no3,z$org,z$chl,z$bc); Vt <- rowSums(V); stopifnot(all(Vt>0)); f <- V/Vt; colnames(f) <- CP$comp
kap <- as.vector(f%*%CP$kappa)
dry_index <- function(norg=1.55) { n <- CP$n; n[3] <- norg; list(n=as.vector(f%*%n),k=as.vector(f%*%CP$k)) }
sensor_aw <- function(rh=z$rh_in,cap=.90) a_water(pmin(pmax(rh,0),1),z$tc_in,cap)
ll <- function(gw) { a <- function(m) (m^2-1)/(m^2+2); m <- complex(real=CP$n,imaginary=CP$k); s <- as.vector(f%*%a(m))+gw*a(NW+0i); s <- s/(1+gw); r <- sqrt((1+2*s)/(1-s)); list(n=Re(r),k=Im(r)) }     # Lorentz-Lorenz, gw = water volume per dry volume
cotterell <- function(aw,gw) { x <- 100*aw; n0 <- 1.3764+.8552e-2*x-2.7632e-4*x^2+3.3769e-6*x^3-1.5096e-8*x^4; n1 <- -5.7022e-2+46.6467e-4*x-82.4706e-6*x^2+42.4736e-8*x^3; ns <- n0+n1*((525/657)^2-1); w <- aw/(1-aw)
  salt <- f[,c(1,2,4)]; vw <- as.vector(salt%*%CP$kappa[c(1,2,4)])*w; vs <- rowSums(salt)+vw; nv <- (as.vector(salt%*%CP$n[c(1,2,4)])+NW*vw)/vs; ni <- fifelse(aw>=.40|vs<=0,ns,nv); ow <- .15*f[,3]*w
  list(n=(vs*ni+f[,3]*CP$n[3]+ow*NW+f[,5]*CP$n[5])/(1+gw),k=f[,5]*CP$k[5]/(1+gw)) }
## dry k from AE33 (model D). d = diameters of the measured distribution
solve_k <- function(babs,n,d) { j <- function(i,b) (b-1)*length(U$n)+i; pos <- findInterval(log(d),U$lD); w <- (log(d)-U$lD[pos])/(U$lD[pos+1]-U$lD[pos]); cub <- exp(3*U$lD); at <- function(col) { a <- U$abs[,col]/cub; ((1-w)*a[pos]+w*a[pos+1])*d^3 }
  T <- sapply(seq_along(U$k),function(b) as.vector(NA)); A <- array(0,c(nrow(N),length(U$n),length(U$k))); for(b in seq_along(U$k)) A[,,b] <- N%*%sapply(seq_along(U$n),function(i) at(j(i,b)))
  p <- (n-U$n[1])/.01+1; i <- floor(p); g <- p-i; h <- seq_len(nrow(N)); Y <- z$stp*sapply(seq_along(U$k),function(b) (1-g)*A[cbind(h,i,b)]+g*A[cbind(h,i+1,b)])      # Mm-1 at standard conditions
  k <- vapply(h,function(q) min(.5,approx(Y[q,],U$k,babs[q],rule=2)$y),0); attr(k,"hit") <- mean(babs>Y[,which(U$k==.5)]); attr(k,"babs_model_at_k") <- NULL; k }
## response: gs = growth from measured to in-sensor diameter; vdry = dry volume / measured volume
resp <- function(n,k,gs=1,d=um,vdry=1,P="scatter") { gs <- rep_len(gs,nrow(N)); vdry <- rep_len(vdry,nrow(N)); n <- rep_len(n,nrow(N)); k <- rep_len(k,nrow(N)); ld <- log(d); v3 <- vol1(d); use <- which(d>=.06)
  r <- mclapply(split(seq_len(nrow(N)),cut(seq_len(nrow(N)),CORES*4,labels=FALSE)),function(ii) t(vapply(ii,function(q) { l <- ld[use]+log(gs[q]); D <- exp(l); s <- exp(approx(U$lD,lut_col(U,n[q],k[q]),l)$y); a <- N[q,use]*s*S_eff(D); pp <- if(P=="scatter") P_star(s) else P_fig5(D); c(sum(a*pp),sum(a)) },c(0,0))),mc.cores=CORES)
  r <- do.call(rbind,r); s0 <- 0; tv <- as.vector(N%*%v3)*vdry
  lo <- which(d<.06); if(length(lo)) { sl <- csec(d[lo],M0)[,"sca"]; r[,2] <- r[,2]+as.vector(N[,lo,drop=FALSE]%*%sl)*gs^6 }   # Rayleigh range below 0.06 um (under 0.1% of the signal), index left at 1.52
  r/tv }
