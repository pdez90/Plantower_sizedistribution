# simulation.R   Simulated sensor with a known response: one(case) runs one simulation, K() describes a case. Needs paper_setup.R. Settings, with the main analysis as default:
#   SIM_SIZING   sizing efficiency as a function of diameter       BIGC          share of volume above 0.81 um, median on the logit scale
#   SIM_FITTED   fitted response from changed size and composition (NULL: response fitted to the real days)       SIM_BY_SITE   also return the MAE cut from size by site
if(!exists("SIM_SIZING")) SIM_SIZING <- eff_table1; if(!exists("BIGC")) BIGC <- -1.5; if(!exists("SIM_FITTED")) SIM_FITTED <- NULL; if(!exists("SIM_BY_SITE")) SIM_BY_SITE <- FALSE
# Composition term. The shares are of the masses the instrument reports (organics, sulfate ion, nitrate ion), so sulfate and nitrate are first turned into ammonium sulfate (x 1.375) and ammonium nitrate (x 1.29), as in the optical model. vo = volume of each component per unit of dry mass
S <- cbind(D$s_so4,D$s_no3); org <- pmax(0,1-S[,1]-S[,2]); ms <- cbind(org,1.375*S[,1],1.29*S[,2]); vo <- sweep(ms/rowSums(ms),2,c(1.4,1.77,1.72),`/`); vt <- rowSums(vo); aw <- pmin(D$rh,.9)
COMP <- log(vt)+log(1+as.vector(vo%*%c(.1,.53,.67))/vt*aw/(1-aw))        # volume per mass (densities) and water uptake (kappa 0.10 organics, 0.53 ammonium sulfate, 0.67 ammonium nitrate)
bx <- function(d) model.matrix(~ly+rh+I(rh^2)+tc+V3+s_so4+s_no3,d); XB <- bx(D); fs <- rep(NA_real_,N); RES <- fs; for(s in S3) { i <- IX[[s]]; b <- fit(XB[i,],D$lr[i]); fs[i] <- XB[i,]%*%b; RES[i] <- D$lr[i]-fs[i] }
wa <- sqrt(1/as.vector(table(D$site)[D$site])); FC <- as.vector(XB%*%fit(XB*wa,D$lr*wa)); wid <- as.integer(factor(paste(D$site,D$week)))
rel <- local({ v <- function(x) H$scatter(x)*SIM_SIZING(x)/(pi/6*x^3); dd <- exp(seq(log(.81),log(2.5),length.out=30)); mean(vapply(dd,v,0)) }); QQ <- rel/exp(D$V3); cat("\nResponse per volume of 0.81 to 2.5 um particles, relative to the measured range: median",round(median(QQ),2),"\nSensor noise (SD of log ratio left after weather, size and composition):",round(sapply(IX,function(i) sd(RES[i])),2),"\n")
sdv <- function(x) ave(x,D$site,FUN=sd)
one <- function(cs) { V <- D$V3; S1 <- S; L <- D$ly; C1 <- COMP; if(isTRUE(cs$decor)) V <- VD; e <- RES*sample(c(-1,1),max(wid),TRUE)[wid]*cs$noise
  if(cs$shuffle) { p <- unlist(lapply(IX,function(i) sample(i)),use.names=FALSE); V <- V[p]; S1 <- S1[p,]; v2 <- vo[p,]; vt2 <- rowSums(v2); C1 <- log(vt2)+log(1+as.vector(v2%*%c(.1,.53,.67))/vt2*aw/(1-aw)) }
  lr <- switch(cs$truth,physics=cs$g*V+cs$comp*C1,site=if(is.null(SIM_FITTED)) fs else SIM_FITTED(V,S1),common=FC,weather=0)
  if(cs$big) { f <- plogis(BIGC+.4*rnorm(max(wid))[wid]+.45*rnorm(N)); lr <- lr+log(1-f+f*QQ) }
  lp <- L+lr+e; lyr <- L+rnorm(N,0,cs$ref); Vr <- V+rnorm(N)*sdv(D$V3)*cs$snoise; Sr <- S1+cbind(rnorm(N)*sdv(S[,1]),rnorm(N)*sdv(S[,2]))*cs$snoise
  r <- score(errs(lp,lyr,Vr,Sr),lp,lyr); c(r[[1]][6:8,4]-r[[1]][5,4],r[[2]][6:8,4]-r[[2]][5,4],r[[3]][9,4]-r[[3]][10:12,4],r[[4]][9,4]-r[[4]][10:12,4],r[[1]][5,4],r[[3]][9,4],r[[4]][9,4],r[[1]][1,4]-r[[1]][2:4,4],r[[3]][1,4]-r[[3]][2:4,4],if(SIM_BY_SITE) r[[3]][9,1:3]-r[[3]][10,1:3]) }
K <- function(name,truth="physics",g=1,comp=1,noise=1,ref=0,snoise=0,big=FALSE,shuffle=FALSE) list(name=name,truth=truth,g=g,comp=comp,noise=noise,ref=ref,snoise=snoise,big=big,shuffle=shuffle)
