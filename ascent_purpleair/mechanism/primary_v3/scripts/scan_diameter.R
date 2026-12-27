# scan_diameter.R (P): diameter after the scan correction. Z(D_true) = zeta x Z(D_assigned), Z proportional to slip(D)/D. um in, um out
# Slip correction of Kim et al. (2005); mean free path 0.0673 um, as in the ASCENT files. zeta 1.136: 3083 DMA, 109 s ramp (Yang, Flagan and Ng, preprint, December 2026)
scan_slip <- function(D,mfp=.0673) { k<-2*mfp/D; 1+k*(1.165+.483*exp(-.997/k)) }
scan_Z <- function(D) scan_slip(D)/D
scan_true <- function(D,zeta=1.136) vapply(D,function(d) uniroot(function(x) scan_Z(x)/(zeta*scan_Z(d))-1,c(d/3,d*1.01),tol=1e-12)$root,0)
