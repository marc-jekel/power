# Table 1: deteriorating power with multiple predictions (one group)
# Conventional power to reject all k Null hypotheses, without and with Bonferroni correction.
source("_helpers.R")
a <- power_grid(n = c(20, 100, 200, 500), k = c(1, 15, 30), bf = FALSE)
b <- power_grid(n = c(20, 100, 200, 500), k = c(15, 30), bonferroni = TRUE, bf = FALSE)
print(a[, c("n", "k", "power")]); print(b[, c("n", "k", "power")])
table_pdf(list("Without correction" = a[, c("n", "k", "power")],
               "With Bonferroni correction (alpha / k)" = b[, c("n", "k", "power")]),
          out_file("Tbl_1_Conventional_Power.pdf"), "Table 1: conventional power to reject all k Null hypotheses")
