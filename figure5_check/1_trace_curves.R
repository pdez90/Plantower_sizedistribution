# 1_trace_curves.R: read the curves of Ouimette et al. (2024) from the published images.
# Images: Figures 5 and 7 as embedded in the article PDF, Figures S53 and S54 from the supplement.
# They belong to the publisher: do not put source_images/ in a public repository.
# S54 shows the PMS5003 curve of Figure 5 as a solid line, so it can be read without dash gaps.
library(data.table)
img <- function(f) { a <- if (grepl("jpg$", f)) jpeg::readJPEG(f) else png::readPNG(f)
  if (dim(a)[3] == 4) for (k in 1:3) a[,,k] <- a[,,k]*a[,,4] + 1 - a[,,4]; a[,,1:3] }
f5 <- img("source_images/figure5.jpg"); f7 <- img("source_images/figure7.jpg")
s53 <- img("source_images/figureS53.png"); s54 <- img("source_images/figureS54.png")
dark <- function(a) 1 - (a[,,1] + a[,,2] + a[,,3])/3
# Axis calibration: centre of each gridline (sub-pixel), then a straight-line fit
ctr <- function(v, p, h) sapply(p, function(q) { i <- round(q) + (-h:h); w <- pmax(v[i] - min(v[i]), 0); sum(i*w)/sum(w) })
cal <- function(px, val) { m <- lm(px ~ val); list(a = coef(m)[[1]], b = coef(m)[[2]], rms = sqrt(mean(resid(m)^2))) }
dv <- c(1:10, 20, 30, 40, 50, 60, 70, 80, 90, 100)/10
A <- list(
 f5x  = cal(ctr(colMeans(dark(f5)[535:553,]), c(238,297.7,340,373,399.7,422.6,442.4,459.6,475.3,577.4,637.2,679.7,712.6,739.4,762.3,781.8,799.4,814.9), 3), log10(dv[-1])),
 f5y  = cal(ctr(rowMeans(dark(f5)[,106:130]), 12.5 + (5 - seq(5,0,-.5))*104.18, 3), seq(5,0,-.5)),
 s53x = cal(ctr(colMeans(dark(s53)[525:540,]), c(223.7,289.4,336.3,372.5,402,427.6,448.8,468.2,485,598.2,664,710.8,747), 2), log10(dv[2:14])),
 s53y = cal(ctr(rowMeans(dark(s53)[,150:180]), c(171.8,247.4,322.4,397.4,473), 3), 5:1),
 s54x = cal(ctr(colMeans(dark(s54)[500:520,]), c(107.5,225,293,342,380,411,437,460,480,497.5), 1), log10(dv[1:10])),
 s54y = cal(ctr(rowMeans(dark(s54)[,110:200]), c(93.5,171.5,250,329,408,486,564.5), 2), seq(3,0,-.5)))
# In each pixel column, the ink-weighted centre of the thickest run of the curve's colour
trace <- function(a, ink, xr, yr, thr, cx, cy, boxes) {
  W <- ink(a); dim(W) <- dim(a)[1:2]; for (b in boxes) W[b[3]:b[4], b[1]:b[2]] <- 0
  out <- rbindlist(lapply(xr[1]:xr[2], function(j) { v <- W[,j]; v[-(yr[1]:yr[2])] <- 0; v[v < thr/2] <- 0
    if (max(v) < thr) return(NULL)
    i <- which(v > 0); g <- cumsum(c(1, diff(i) > 2)); s <- tapply(v[i], g, sum); ii <- i[g == names(which.max(s))]
    data.table(px = j, py = sum(ii*v[ii])/sum(v[ii])) }))
  out[, .(D = 10^((px - cx$a)/cx$b), y = (py - cy$a)/cy$b)] }
black <- function(a) pmax((.62 - pmax(a[,,1], a[,,2], a[,,3]))/.62, 0)
red   <- function(a) pmax(a[,,1] - a[,,2], 0)*(a[,,1] > .6)
blue  <- function(a) pmax(a[,,3] - pmax(a[,,1], a[,,2]), 0)
key5 <- list(c(633,833,14,113)); box53 <- list(c(125,345,135,280), c(555,800,135,285), c(430,462,195,218), c(498,524,195,218))
box54 <- list(c(447,671,198,348), c(546,782,371,531), c(445,475,374,402), c(505,530,472,500))
tr <- rbindlist(list(
  "Figure 5, ideal"       = trace(f5,  black, c(135,812), c(8,553),   .35, A$f5x,  A$f5y,  key5),
  "Figure 5, PMS5003"     = trace(f5,  red,   c(135,812), c(60,548),  .25, A$f5x,  A$f5y,  key5),
  "Figure S53, RH 21%"    = trace(s53, black, c(113,857), c(170,545), .35, A$s53x, A$s53y, box53),
  "Figure S53, RH 89%"    = trace(s53, blue,  c(200,857), c(170,545), .35, A$s53x, A$s53y, box53),
  "Figure S54, RH 21%"    = trace(s54, black, c(170,884), c(140,563), .30, A$s54x, A$s54y, box54),
  "Figure S54, RH 89%"    = trace(s54, blue,  c(200,884), c(200,563), .30, A$s54x, A$s54y, box54)), idcol = "curve")
# Drop columns where the marker or a gridline replaces the curve, and S54 below 0.015 m2/g, where the axis hides it
tr <- tr[!(curve == "Figure S53, RH 89%" & (D > .87 & D < 1.02 | D > 1.08))]
tr <- tr[!(curve %like% "S54" & y < .015)]
tr <- tr[!(curve == "Figure S54, RH 89%" & ((D > .73 & D < .90) | (D > 1.03 & D < 1.36)))]
fwrite(tr, "output/traced_curves.csv")
cat("Calibration residuals (pixels, RMS):\n"); print(round(sapply(A, `[[`, "rms"), 2))
cat("Pixels per decade of diameter / per m2 g-1:\n"); print(round(sapply(A, function(z) abs(z$b)), 1))
