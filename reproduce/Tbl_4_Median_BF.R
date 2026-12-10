# Table 4: median Bayes factors (one group); the manuscript used the finer bin size h = 0.002
source("_helpers.R")
g <- power_grid(n = c(5, 10, 20, 100), k = c(6, 15, 30), h = 0.002)
tab <- g[, c("n", "k", "median_bf_h0", "median_bf_ha", "median_bf_ratio")]
names(tab) <- c("n", "k", "median BF(jH_0 vs UBM)", "median BF(jH_A vs UBM)", "median BF(jH_A vs jH_0)")
print(tab)
table_pdf(list(tab), out_file("Tbl_4_Median_BF.pdf"), "Table 4: median Bayes factors")
