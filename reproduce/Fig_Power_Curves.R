# Figures 2, 3 and 5: power (dashed) and Bayes factor power (solid) for up to 50 joint predictions,
# one group with tau = 10 and tau = 100, and treatment versus control
source("_helpers.R")
g <- power_grid(n = c(5, 10, 20, 100), k = 1:50)
plot_pdf(plot(g), out_file("Fig_Power_Curves_tau10.pdf"), 7, 4.5)
g100 <- power_grid(n = c(5, 10, 20, 100), k = 1:50, tau = 100)
plot_pdf(plot(g100), out_file("Fig_Power_Curves_tau100.pdf"), 7, 4.5)
g2 <- power_grid(n = c(5, 10, 20, 100), k = 1:50, design = "two_group")
plot_pdf(plot(g2), out_file("Fig_Power_Curves_Two_Group.pdf"), 7, 4.5)
