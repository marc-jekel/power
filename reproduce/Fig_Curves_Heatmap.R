# Power curves (Bayes factor power solid, conventional power dashed), heatmap, and the
# disjunction with Bonferroni correction (one group); tau = 10 and tau = 100; two groups
source("_helpers.R")
g <- power_grid(n = c(5, 10, 20, 100), k = 1:50)
plot_pdf(plot(g), out_file("Fig_Power_Curves_tau10.pdf"), 7, 4.5)
plot_pdf(plot(g, type = "heatmap"), out_file("Fig_Power_Heatmap_tau10.pdf"), 7, 3)
g100 <- power_grid(n = c(5, 10, 20, 100), k = 1:50, tau = 100)
plot_pdf(plot(g100), out_file("Fig_Power_Curves_tau100.pdf"), 7, 4.5)
g2 <- power_grid(n = c(5, 10, 20, 100), k = 1:50, design = "two_group")
plot_pdf(plot(g2), out_file("Fig_Power_Curves_Two_Group.pdf"), 7, 4.5)
g_any <- power_grid(n = c(5, 10, 20, 100), k = 1:50, rule = "any", bonferroni = TRUE, bf = FALSE)
plot_pdf(plot(g_any, metric = "power"), out_file("Fig_Disjunction_Bonferroni.pdf"), 7, 4)
