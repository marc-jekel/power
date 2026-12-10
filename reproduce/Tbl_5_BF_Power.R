# Table 5: Bayes factor power, P(BF(jH_A vs UBM) > 10) (one group)
source("_helpers.R")
g <- power_grid(n = c(5, 10, 20, 100), k = c(6, 15, 30))
tab <- g[, c("n", "k", "bf_power_ubm")]; names(tab)[3] <- "BF power"
print(tab)
table_pdf(list(tab), out_file("Tbl_5_BF_Power.pdf"), "Table 5: Bayes factor power")
