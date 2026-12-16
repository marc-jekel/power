# Table 1: deteriorating power with multiple predictions (one group)
# Conventional power to reject all k Null hypotheses, without and with Bonferroni correction.
source("_helpers.R"); source("_paper_tables.R")
n <- c(20, 100, 200, 500)
a <- power_grid(n = n, k = c(1, 15, 30), bf = FALSE)
b <- power_grid(n = n, k = c(15, 30), bonferroni = TRUE, bf = FALSE)
print(a[, c("n", "k", "power")]); print(b[, c("n", "k", "power")])
get <- function(d, n, k) f_power(d$power[d$n == n & d$k == k])
paper_table("Tbl_1_Conventional_Power", 1, "Deteriorating Power with Multiple Predictions", "cccccc",
  c("Sample Size & & \\multicolumn{2}{c}{With Bonferroni Correction} & \\multicolumn{2}{c}{Without Bonferroni Correction} \\\\",
    "\\cmidrule(lr){3-4} \\cmidrule(lr){5-6}",
    "per Prediction & 1 Prediction & 15 Predictions & 30 Predictions & 15 Predictions & 30 Predictions\\\\", "\\midrule",
    vapply(n, function(i) paste(i, get(a, i, 1), get(b, i, 15), get(b, i, 30), get(a, i, 15), get(a, i, 30), sep = " & "), "") |> paste("\\\\")),
  "Each table entry is the statistical power to reject $H_0: \\theta \\leq \\theta_0=0.5$ ($p<0.05$) in all predictions. We assume that $H_A$ with $\\theta_A = 0.6$ holds in each condition. Columns consider 1, 15 or 30 predictions. Rows consider different sample sizes (per prediction).",
  width = 8.6, height = 3)
