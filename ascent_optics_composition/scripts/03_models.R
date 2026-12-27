# 03_models.R: hourly response of models A to D and every sensitivity, then daily ln R. No PurpleAir PM is used.
source("scripts/model_functions.R")
aw <- sensor_aw(); Gv <- G_V(kap,aw); Gd <- Gv^(1/3); di <- dry_index(); wet <- function(d,Gv) list(n=(d$n+(Gv-1)*NW)/Gv,k=d$k/Gv); wi <- wet(di,Gv)
cat("hand check of growth, 0.25 um, kappa 0.30:",round(.25*G_V(.3,.5)^(1/3),3),round(.25*G_V(.3,.8)^(1/3),3),"(0.273, 0.325)\n"); CT <- mean(c(1.82,1.96,2.50)); babs <- function(ct) z$ebc660*10.35*1.39/ct
kD <- solve_k(babs(CT),di$n,um); cat("share of hours where b_abs cannot be reached:",attr(kD,"hit"),"\n"); dk <- function(k) wet(list(n=di$n,k=as.vector(k)),Gv)
H <- list(); add <- function(name,r) { H[[name]] <<- r; cat(format(Sys.time(),"%H:%M:%S"),name,"\n") }
c0 <- csec(um,M0)[,"sca"]; tv0 <- as.vector(N%*%vol1(um)); add("A",cbind(N%*%(c0*S_eff(um)*P_fig5(um)),N%*%(c0*S_eff(um)))/tv0); a2 <- resp(1.52,.002); cat("table against direct Mie, model A, largest relative difference:",signif(max(abs(a2/H$A-1)),2),"\n")
add("B",resp(di$n,di$k)); add("C",resp(wi$n,wi$k,Gd)); w <- dk(kD); add("D",resp(w$n,w$k,Gd)); add("C-diameter",resp(di$n,di$k,Gd)); add("C-index",resp(wi$n,wi$k))
s <- "A: "; cA <- csec(um_c,M0)[,"sca"]; add("A: corrected diameters",cbind(N%*%(cA*S_eff(um_c)*P_fig5(um_c)),N%*%(cA*S_eff(um_c)))/as.vector(N%*%vol1(um_c)))
add("C: corrected diameters",resp(wi$n,wi$k,Gd,um_c)); kc <- solve_k(babs(CT),di$n,um_c); w <- dk(kc); add("D: corrected diameters",resp(w$n,w$k,Gd,um_c))
add("C: P on diameter",resp(wi$n,wi$k,Gd,P="diameter")); w <- dk(kD); add("D: P on diameter",resp(w$n,w$k,Gd,P="diameter")); add("B: P on diameter",resp(di$n,di$k,P="diameter"))
w <- ll(Gv-1); add("C: Lorentz-Lorenz mixing",resp(w$n,w$k,Gd)); w <- cotterell(aw,Gv-1); add("C: Cotterell solution index",resp(w$n,w$k,Gd))
rhv <- function(rh,cap=.90) { G <- G_V(kap,sensor_aw(rh,cap)); w <- wet(di,G); list(w=w,g=G^(1/3)) }
for(v in list(list("C: sensor RH +10",z$rh_in+.10),list("C: sensor RH -10",z$rh_in-.10),list("C: ambient RH minus 9.7",z$rh_out-.097))) { if(anyNA(v[[2]])) v[[2]][is.na(v[[2]])] <- z$rh_in[is.na(v[[2]])]; q <- rhv(v[[2]]); add(v[[1]],resp(q$w$n,q$w$k,q$g)) }
for(cap in c(.85,.95)) { q <- rhv(z$rh_in,cap); add(paste0("C: RH cap ",100*cap,"%"),resp(q$w$n,q$w$k,q$g)) }
for(r in c(.35,.50)) { Gs <- G_V(kap,a_water(rep(r,nrow(z)),z$tc_in)); add(paste0("C: SMPS sample at ",100*r,"% RH"),resp(wi$n,wi$k,Gd/Gs^(1/3),vdry=1/Gs)) }
for(ct in c(1.82,2.50)) { k <- solve_k(babs(ct),di$n,um); w <- dk(k); add(sprintf("D: C_true %.2f",ct),resp(w$n,w$k,Gd)) }; k5 <- solve_k(babs(CT)/2,di$n,um); w <- dk(k5); add("D: half of b_abs",resp(w$n,w$k,Gd))
for(no in c(1.45,1.60)) { d2 <- dry_index(no); w <- wet(d2,Gv); add(sprintf("C: organics index %.2f",no),resp(w$n,w$k,Gd)); add(sprintf("B: organics index %.2f",no),resp(d2$n,d2$k)) }
## table against direct Mie for 60 random hours of models C and D
set.seed(5); i <- sample(nrow(z),60); w <- dk(kD); chk <- function(n,k,nm) max(abs(sapply(i,function(q) { D <- um*Gd[q]; s <- csec(D,complex(real=n[q],imaginary=k[q]))[,"sca"]; sum(N[q,]*s*S_eff(D)*P_star(s))/sum(N[q,]*vol1(um)) })/H[[nm]][i,1]-1)); cat("table against direct Mie, 60 hours, largest relative difference: C",signif(chk(wi$n,wi$k,"C"),2)," D",signif(chk(w$n,w$k,"D"),2),"\n")
Q <- data.table(site=z$site,day=z$day,rh_in=z$rh_in,kappa=kap,growth=Gd,n_dry=di$n,k_dry=di$k,n_wet=wi$n,k_wet=wi$k,k_dry_AE33=as.vector(kD),b_abs=babs(CT)); pc <- function(v,p) round(quantile(v,p),3); m <- melt(Q,id.vars=c("site","day")); S <- m[,.(p05=pc(value,.05),median=pc(value,.5),p95=pc(value,.95)),by=.(site,variable)]; fwrite(S,O("2_composition_water_index.csv")); print(dcast(S[,x:=sprintf("%.3f / %.3f / %.3f",p05,median,p95)],variable~factor(site,S5),value.var="x"))
M <- as.data.table(do.call(cbind,H)); setnames(M,paste(rep(names(H),each=2),c("P","noP"),sep="|")); R <- cbind(z[,.(site,day)],M)[,lapply(.SD,mean),by=.(site,day)]; stopifnot(!anyNA(R)); saveRDS(list(R=R,variants=names(H)),L("daily_R.rds"))
E <- Q[,.(rh_day=mean(rh_in),growth=mean(growth)),by=.(site,day)]; saveRDS(E,L("daily_state.rds")); fwrite(R[,c(list(days=.N),lapply(.SD,function(v) round(mean(v),4))),by=site,.SDcols=-(1:2)],O("2_mean_R.csv")); print(R[,c(list(days=.N),lapply(.SD,function(v) round(mean(v),2))),by=site,.SDcols=c("A|P","B|P","C|P","D|P","C-diameter|P","C-index|P","A|noP","B|noP","C|noP","D|noP")])
