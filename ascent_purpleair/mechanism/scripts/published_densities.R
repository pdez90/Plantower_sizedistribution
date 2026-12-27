# published_densities.R   Shared by 13_density_by_size.R and 27_surplus_robustness.R: published effective density by size
T2<-list(Riverside=list(c(50,118,146,202),c(1.40,1.40,1.29,1.06)),`Los Angeles`=list(c(50,118,146,202,322,414),c(1.14,1.12,1.21,1.14,.86,.73)),Atlanta=list(c(107,309),c(1.58,1.62)),Houston=list(c(46,81,151,240,350),c(1.55,1.55,1.54,1.54,1.50)))
rho<-function(q,ext) { a<-log(T2[[q]][[1]]/1000);b<-T2[[q]][[2]];n<-length(a);r<-approx(a,b,log(um),rule=2)$y; if(ext){j<-log(um)>a[n];r[j]<-pmax(.5,b[n]+(b[n]-b[n-1])/(a[n]-a[n-1])*(log(um[j])-a[n]))}; r }
