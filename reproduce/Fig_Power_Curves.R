# Figures 2, 3 and 5: power (dashed) and Bayes factor power (solid) for up to 30 joint predictions,
# one group with tau = 10 and tau = 100, and treatment versus control
source("_helpers.R"); source("_paper_figures.R")
g <- power_grid(n = c(5, 10, 20, 100), k = 1:30)
paper_curves(g, out_file("Fig_Power_Curves_tau10.pdf"))
paper_curves(power_grid(n = c(5, 10, 20, 100), k = 1:30, tau = 100), out_file("Fig_Power_Curves_tau100.pdf"))
paper_curves(power_grid(n = c(20, 30, 40, 50, 100), k = 1:30, design = "two_group"), out_file("Fig_Power_Curves_Two_Group.pdf"), two_group = TRUE)
