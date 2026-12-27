# followup_checks.R   Exploratory: written after seeing composition_transfer.R's result, to find out why it differs from JPL.
# Run: Rscript followup_checks.R
HERE0 <- "./aim1_composition"
invisible(capture.output(source(file.path(HERE0,"composition_transfer.R"))))
SITES5 <- SITES
source(file.path(HERE0,"held_out_months.R"))
b0 <- F[[BASE]]; ks3 <- c("base","core","all shares")
FS <- list(base=b0,core=paste0(b0,"+s_so4+s_no3"),`all shares`=paste0(b0,"+a_org+a_so4+a_no3+a_bc+a_dust"))

cat("\n== A. Local calibration, whole months held out, same share definitions at every site\n")
jj <- fread(file.path(HERE,"jpl_purpleair_filter_composition_days.csv"))[,day:=as.integer(as.Date(t0))]
JL <- merge(J,jj[,.(day,a_org=f_OM,a_so4=so4,a_no3=no3,a_bc=f_BC,a_dust=f_soil)],by="day"); stopifnot(nrow(JL)==nrow(J))
A <- main[!is.na(s_bc)&!is.na(s_dust)][,`:=`(a_org=org/tot,a_so4=so4/tot,a_no3=no3/tot,a_bc=bc/tot)][,a_dust:=0]   # shares sum to 1 at ASCENT, so dust is the remainder there
FA <- FS; FA[[3]] <- sub("\\+a_dust","",FA[[3]])
PA <- rbind(lomo(JL,FS),lomo(A,FA),fill=TRUE); st <- c("JPL",SITES5)
print(r2(dcast(sc(PA,ks3),factor(model,ks3)~factor(site,st),value.var="MAE")))
for(k in ks3[2:3]) print(r2(gain(PA,"base",k,st)))
cat("Spread (5th-95th) of log(PurpleAir/reference), organic share and dust share\n"); q <- function(x) paste(round(quantile(x,c(.05,.95),na.rm=TRUE),2),collapse=" to ")
print(PA[,.(n=.N,log_ratio=q(lp-ly),sd_log_ratio=round(sd(lp-ly),2),org=q(a_org),dust=if(site[1]=="JPL") q(a_dust) else q(dust/tot),no3=q(a_no3),rh=q(rh)),by=site])

cat("\n== B. Leave one site out, without Rubidoux\n"); s4 <- setdiff(SITES5,"Rubidoux"); K3 <- names(F)[1:3]; FF <- F; F <- F[1:3]
P4 <- loso(main[site%in%s4],s4); B4 <- dcast(sc(P4,c("EPA correction",K3)),factor(model,KS)~site,value.var="MAE")[,Mean:=rowMeans(.SD),.SDcols=s4]; G4 <- gain(P4,BASE,CORE,s4); print(r2(B4)); print(r2(G4))
fwrite(B4,"aim1_composition/output/transfer_without_rubidoux_mae.csv"); fwrite(G4,"aim1_composition/output/transfer_without_rubidoux_reduction.csv") # MAE by station left out, and its reduction with composition; Rubidoux in neither training nor testing

cat("\n== C. EPA correction against the humidity and temperature model at sites left out\n"); P5 <- loso(main); print(r2(gain(P5,BASE,"EPA correction",SITES5))); print(r2(gain(J,BASE,"EPA correction","JPL")[1]))

cat("\n== D. Does the predicted size response transfer? Days with good size data, three main sites\n")
z <- m[smps_qc%in%1&smps_month_plausible%in%TRUE&is.finite(size_pred)&size_pred>0&!(site=="Rubidoux"&hour>=as.POSIXct("2024-07-18",tz="UTC")&hour<as.POSIXct("2024-07-31",tz="UTC"))]
z <- unique(z[,.(site,hour,day=as.integer(local_std_day),size_pred)],by=c("site","hour"))[,.(hz=.N,lsp=log(mean(size_pred))),by=.(site,day)][hz>=18]
Z <- merge(main,z,by=c("site","day"))[site%in%c("Rubidoux","LookRock","SouthDeKalb")]; s3 <- unique(Z$site); print(Z[,.(days=.N,weeks=uniqueN(week),lsp=q(lsp)),by=site])
F <- c(FF[1:3],list(`+ size response`=paste0(b0,"+lsp"),`+ size + core`=paste0(b0,"+lsp+s_so4+s_no3"))); PZ <- loso(Z,s3); kz <- c("EPA correction",names(F))
print(r2(dcast(sc(PZ,kz),factor(model,kz)~site,value.var="MAE")[,Mean:=rowMeans(.SD),.SDcols=s3])); print(r2(gain(PZ,BASE,"+ size response",s3)))
F <- FF

cat("\n== E. How much does a short local collocation buy? One scaling factor from N consecutive days, tested on all other days\n")
nd <- c(7,14,30,60); E <- rbindlist(lapply(SITES5,function(s) { d <- P5[site==s][order(day)]; rbindlist(lapply(c(BASE,"EPA correction"),function(k) rbindlist(lapply(c(0,nd),function(N) {
  e <- if(N==0) mean(abs(d[[k]]-d$ref)) else if(nrow(d)<N+30) NA_real_ else mean(sapply(sample(nrow(d)-N+1,min(200,nrow(d)-N+1)),function(i) { a <- i:(i+N-1); f <- median(d$ref[a]/pmax(d[[k]][a],.5)); mean(abs(f*d[[k]][-a]-d$ref[-a])) }))
  data.table(site=s,model=k,days=N,MAE=e) })))) }))
print(r2(dcast(E,model+days~site,value.var="MAE")[,Mean:=rowMeans(.SD,na.rm=TRUE),.SDcols=SITES5])); fwrite(E,O("local_days_needed.csv")); cat("\nDONE\n")
