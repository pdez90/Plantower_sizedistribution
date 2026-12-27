# optics.R: Mie code, sizing, attenuation, composition and water. No PurpleAir data are used here.
LAMBDA <- 0.657; M0 <- complex(real=1.52,imaginary=0.002)
mie_q <- function(x,m) {                                      # scattering and extinction efficiency of a sphere, m = n + ik
  n_max <- as.integer(x+4*x^(1/3)+2); mx <- m*x; nd <- as.integer(max(n_max,Mod(mx))+16)
  D <- complex(nd+1); for(n in nd:1) D[n] <- n/mx-1/(D[n+1]+n/mx)
  p0 <- cos(x); p1 <- sin(x); c0 <- -sin(x); c1 <- cos(x); s <- 0; e <- 0
  for(n in seq_len(n_max)) { p <- (2*n-1)*p1/x-p0; cc <- (2*n-1)*c1/x-c0; xi <- complex(real=p,imaginary=-cc); xi1 <- complex(real=p1,imaginary=-c1)
    ta <- D[n+1]/m+n/x; tb <- D[n+1]*m+n/x; a <- (ta*p-p1)/(ta*xi-xi1); b <- (tb*p-p1)/(tb*xi-xi1)
    s <- s+(2*n+1)*(Mod(a)^2+Mod(b)^2); e <- e+(2*n+1)*Re(a+b); p0 <- p1; p1 <- p; c0 <- c1; c1 <- cc }
  c(sca=2*s/x^2,ext=2*e/x^2) }
csec <- function(D,m) { q <- vapply(D,function(d) mie_q(pi*d/LAMBDA,m),c(0,0)); g <- pi/4*D^2; cbind(sca=q[1,]*g,abs=pmax(q[2,]-q[1,],0)*g) }   # um2
S_eff <- function(D) exp(approx(log(c(.01,.30,.40,.70,1,2,10)),log(c(1,1,.724,.340,.135,.047,.010)),log(D),rule=2)$y)                      # Table 1
P_fig5 <- function(D) approx(c(.20,.22,.24,.25,.26,.28,.30),c(.01,.08,.30,.48,.70,.90,1),D,yleft=0,yright=1)$y                           # Figure 5
.g <- sort(unique(c(seq(.19,.31,by=.0002),.20,.30))); .c0 <- csec(.g,M0)[,"sca"]; stopifnot(!is.unsorted(.c0))
D_equiv <- function(sca) exp(approx(log(.c0),log(.g),log(pmax(sca,1e-30)),yleft=-Inf,yright=Inf)$y)   # diameter of a 1.52+0.002i sphere with the same scattering (inside 0.19-0.31 um)
P_star <- function(sca) { d <- D_equiv(sca); ifelse(d==0,0,ifelse(is.infinite(d),1,P_fig5(d))) }
vol1 <- function(D) pi/6*D^3
## components: ammonium sulfate, ammonium nitrate, organics, ammonium chloride, BC
CP <- data.table::data.table(comp=c("as","an","org","ac","bc"),n=c(1.530,1.554,1.550,1.53,1.95),k=c(0,0,0,0,.79),rho=c(1.769,1.720,1.400,1.720,2.0),kappa=c(.5,.6,.15,.5,0)); NW <- 1.331
volumes <- function(so4,no3,org,chl,bc) cbind(as=1.375*so4,an=1.29*no3,org=org,ac=1.51*chl,bc=bc)%*%diag(1/CP$rho)            # um3 per cm3
a_water <- function(rh,tc,cap=.90) pmin(rh,cap)/exp(4*.072*.018/(1000*8.314*(tc+273.15)*200e-9))
G_V <- function(kappa,aw) 1+kappa*aw/(1-aw)
## Look-up table of cross-sections
lut_file <- "local_only/lut.rds"
make_lut <- function() { lD <- seq(log(.010),log(2.0),length.out=450); n <- seq(1.33,1.97,by=.01); k <- c(0,.002,.005,.01,.02,.03,.05,.075,.1,.15,.2,.3,.4,.5,.8); J <- data.table::CJ(k=k,n=n,sorted=FALSE)
  r <- parallel::mclapply(seq_len(nrow(J)),function(i) csec(exp(lD),complex(real=J$n[i],imaginary=J$k[i])),mc.cores=CORES); list(lD=lD,n=n,k=k,sca=log(sapply(r,function(z) z[,1])),abs=sapply(r,function(z) z[,2])) }
# interpolated ln C_sca on the table's diameters, for one index
lut_col <- function(U,n,k,what="sca") { a <- (n-U$n[1])/.01+1; i <- min(max(floor(a+1e-9),1),length(U$n)-1); f <- a-i; stopifnot(f>-1e-6,f<1+1e-6); b <- findInterval(k,U$k,all.inside=TRUE); g <- (k-U$k[b])/(U$k[b+1]-U$k[b]); nn <- length(U$n); M <- U[[what]]; j <- function(ii,bb) (bb-1)*nn+ii
  (1-g)*((1-f)*M[,j(i,b)]+f*M[,j(i+1,b)])+g*((1-f)*M[,j(i,b+1)]+f*M[,j(i+1,b+1)]) }
