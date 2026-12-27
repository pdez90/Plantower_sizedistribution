# composition_growth.R   Shared by 07_nested.R and 19_humidity_check.R: hourly composition, humidity in the sensor, water uptake, refractive index
source("./ascent_purpleair/mechanism/median_rule/scripts/mech_helpers.R"); NC <- 4; HV <- VOL
bc <- fifelse(h$bc_qc%in%1|(h$bc_qc%in%3&h$bc_flag%in%"644A"),h$bc6_STP_ng_m3/1000,NA_real_); g <- h$acsm_qc%in%1; z <- function(v) fifelse(g,pmax(v,0),NA_real_)
C <- data.table(org=z(h$acsm_organics_STP_ug_m3),so4=z(h$acsm_sulfate_STP_ug_m3),no3=z(h$acsm_nitrate_STP_ug_m3),nh4=z(h$acsm_ammonium_STP_ug_m3),bc=pmax(bc,0)); C[,tot:=org+so4+no3+nh4+bc]; ok <- C$tot%in%C$tot[is.finite(C$tot)&C$tot>.2]
# humidity inside the PurpleAir: its own RH, or predicted from EPA RH where missing
hr <- data.table(site=h$site,e=h$rh,p=h$pa_rh/100); hr[,pin:=fifelse(is.na(p),predict(lm(p~e),.SD),p),by=site]; rhi <- pmin(pmax(hr$pin,0),.9); cat("hours with predicted sensor RH, by site:\n"); print(hr[,.(share=mean(is.na(p)),r=cor(e,p,use="c"),median_in=median(p,na.rm=T),median_epa=median(e)),by=site])
# look-up of scattering response: size, real and imaginary index of the wet particle. Efficiency factors are applied at the wet diameter
W <- which(ok); vs <- (C$so4+C$no3+C$nh4)[W]/1.75; vo <- C$org[W]/1.4; vb <- C$bc[W]/1.8; vt <- vs+vo+vb; gw <- ((.6*vs+.1*vo)/vt)*rhi[W]/(1-rhi[W]); gf <- (1+gw)^(1/3); nr <- (1.53*vs+1.50*vo+1.85*vb+1.331*gw*vt)/(vt*(1+gw)); ki <- .71*vb/(vt*(1+gw)); cat("growth factor, n, k (5/50/95%):",round(quantile(gf,c(.05,.5,.95)),3),"|",round(quantile(nr,c(.05,.5,.95)),3),"|",round(quantile(ki,c(.05,.5,.95)),3),"\n")
