# Figure: sampling distribution of the Bayes factor, N = 40, k = 30, treatment vs control
source("_helpers.R")
d <- bf_distribution(n = 40, k = 30, design = "two_group", seed = 1)
print(d)
plot_pdf(plot(d, which = "ha_ubm"), out_file("Fig_BF_Distribution.pdf"), 6.5, 2.6)
