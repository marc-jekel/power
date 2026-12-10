# Table 3: maximum possible Bayes factors for k joint predictions (one group)
source("_helpers.R")
ceiling_bf <- function(k, n = 500) {
  g <- analyze_counts(x = rep(n, k), n = n)      # every observation a success
  g$bf_ha[g$prediction == "joint"]
}
k <- c(1, 15, 30)
tab <- data.frame(k = k, `maximum BF(jH_A vs UBM)` = sapply(k, ceiling_bf), check.names = FALSE)
print(tab)
table_pdf(list(tab), out_file("Tbl_3_Maximum_BF.pdf"), "Table 3: maximum possible Bayes factors")
