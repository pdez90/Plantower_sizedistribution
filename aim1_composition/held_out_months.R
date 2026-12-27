# held_out_months.R   Shared by followup_checks.R and jpl_organic_check.R: predictions for whole months held out within each station. Needs fitp() of composition_data.R.
lomo <- function(D,fs) { D <- copy(D)[,mon:=format(as.Date(day),"%Y-%m")]; for(k in names(fs)) D[,(k):=NA_real_]
  for(s in unique(D$site)) for(mo in unique(D[site==s,mon])) { i <- which(D$site==s&D$mon==mo); tr <- D[site==s&mon!=mo]; if(uniqueN(tr$mon)>=2) for(k in names(fs)) set(D,i,k,fitp(fs[[k]],tr,D[i])) }
  D[!is.na(get(names(fs)[1]))] }
