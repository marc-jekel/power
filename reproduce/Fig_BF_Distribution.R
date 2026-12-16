# Figure 4: distribution of the Bayes factors, N = 40, k = 30, treatment vs control
source("_helpers.R"); source("_paper_figures.R")
library(ggplot2); library(ggtext)     # the labels of the panels are written with ggtext
d <- bf_distribution(n = 40, k = 30, design = "two_group", seed = 1)
print(d)
paper_distribution(d, out_file("Fig_BF_Distribution.pdf"))
