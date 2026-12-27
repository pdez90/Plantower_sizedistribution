# 3_figure.R: overlay of the published and recalculated curves (Supporting Information figure)
library(data.table); library(ggplot2); library(patchwork); source("pms5003_response.R")
tr <- fread("output/traced_curves.csv"); rf <- fread("output/response_factor_traced.csv"); p <- fread("output/fitted_response.csv")
ideal <- function(D) sapply(D, function(d) 1.5*mie(d, 1.51+0i, 0)$q/(1.77*d))
fitted <- function(D) (p$floor + (1-p$floor)*exp(-p$decay*pmax(D-.3,0)))/(1+(D/p$D50)^(-p$k))
g <- exp(seq(log(.1), log(3), length.out = 700)); I <- ideal(g)
th <- theme_classic(base_size = 8) + theme(axis.text = element_text(size = 7, colour = "black"), legend.text = element_text(size = 7), legend.title = element_blank(),
  legend.background = element_blank(), legend.key.width = unit(20,"pt"), legend.key.height = unit(10,"pt"), plot.tag = element_text(size = 9, face = "bold"), panel.grid.major.y = element_line(colour = "grey92", linewidth = .3))
xs <- function(l) scale_x_log10(limits = l, breaks = c(.1,.2,.3,.5,1,2,3), labels = c("0.1","0.2","0.3","0.5","1","2","3"), expand = expansion(mult = .02))
L <- c("Published, ideal (Figure 5)","Published, PMS5003 (Figure S54, RH 21%)","Calculated, ideal (Mie theory)","Calculated, PMS5003 (primary model)")
pub <- rbind(tr[curve == "Figure 5, ideal", .(D, y, k = L[1])], tr[curve == "Figure S54, RH 21%", .(D, y, k = L[2])])[D <= 3]
cal <- rbind(data.table(D = g, y = I, k = L[3]), data.table(D = g, y = I*eff_table1(g)*det_fig5(g), k = L[4]))
d <- rbind(pub, cal)[, k := factor(k, L)]
band <- annotate("rect", xmin = .2, xmax = .3, ymin = -Inf, ymax = Inf, fill = "grey93")
a <- ggplot(d, aes(D, y, colour = k, linetype = k, linewidth = k)) + band + geom_line() + xs(c(.1,3)) +
  scale_colour_manual(values = c("grey60","#E69F6B","black","#0B5394")) + scale_linetype_manual(values = c("solid","solid","22","22")) + scale_linewidth_manual(values = c(1.6,1.6,.5,.6)) +
  scale_y_continuous(limits = c(0,5), breaks = 0:5) + labs(x = "Particle diameter (µm)", y = expression("Mass scattering efficiency ("*m^2~g^{-1}*")"), tag = "A") + th +
  guides(colour = guide_legend(ncol = 1)) + theme(legend.position = "bottom")
M <- c("Published (from Figure S54, RH 21%)","Function fitted to the published curve","Primary model (Table 1 and Figure 5)","Equation 16, capped at 1")
r <- rbind(rf[curve == "Figure S54, RH 21%" & D <= 3, .(D, y = T, k = M[1])], data.table(D = g, y = fitted(g), k = M[2]), data.table(D = g, y = eff_table1(g)*det_fig5(g), k = M[3]), data.table(D = g, y = eff_eq16(g), k = M[4]))[D >= .15][, k := factor(k, M)]
t1 <- data.table(D = c(.4,.7,1,2), y = c(.724,.34,.135,.047))
b <- ggplot(r, aes(D, y, colour = k, linetype = k, linewidth = k)) + band + geom_line() +
  geom_point(data = t1, aes(D, y, shape = "Table 1 of Ouimette et al. (2024)"), inherit.aes = FALSE, size = 1.8, fill = "white", stroke = .6) + scale_shape_manual(values = 21) +
  xs(c(.15,3)) + scale_colour_manual(values = c("#E69F6B","black","#0B5394","#7A7A7A")) + scale_linetype_manual(values = c("solid","13","22","42")) + scale_linewidth_manual(values = c(1.6,.6,.6,.5)) +
  scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.2), expand = expansion(mult = c(.02,.04))) + labs(x = "Particle diameter (µm)", y = "Response relative to ideal nephelometer", tag = "B") + th +
  guides(colour = guide_legend(ncol = 1, order = 1), linetype = guide_legend(ncol = 1, order = 1), linewidth = guide_legend(ncol = 1, order = 1), shape = guide_legend(order = 2)) + theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0,"pt"), legend.margin = margin(0,0,0,0))
ggsave("output/figure_reproduction.png", a + b, width = 7.2, height = 4.3, dpi = 400, device = ragg::agg_png)
