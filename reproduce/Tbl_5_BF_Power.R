# Table 5: Bayes factor power, P(BF(jH_A vs UBM) > 10) (one group)
source("_helpers.R"); source("_paper_tables.R")
n <- c(5, 10, 20, 100); ks <- c(6, 15, 30)
g <- power_grid(n = n, k = ks)
print(g[, c("n", "k", "bf_power_ubm")])
row <- function(i) { d <- g[g$n == i, ]; paste(paste0("$N=$ ", i), paste(f_prob(d$bf_power_ubm[match(ks, d$k)]), collapse = " & "), sep = " & ") }
paper_table("Tbl_5_BF_Power", 5, "Bayes Factor Power to Support $jH_A$ (over UBM) with Multiple Joint Predictions", "cccc",
  c("Sample Size per & \\multicolumn{3}{c}{\\# Joint Predictions} \\\\", "\\cmidrule(lr){2-4}", "Prediction & $k=6$ & $k=15$ & $k=30$ \\\\", "\\midrule",
    paste(vapply(n, row, ""), "\\\\")),
  "Each $H_0: \\theta \\leq 0.5, H_A: \\theta \\gg 0.5$, across $k=$ 6, 15, or 30 predictions, jointly. Each table entry is the probability of obtaining a Bayes factor that exceeds $10$ when drawing a data sample from a population where $jH_A$ holds with each $\\theta_A =0.6$. The label $UBM$ denotes the unconstrained baseline model. Columns consider different numbers of joint predictions. Rows consider different sample sizes $N$ (per prediction).",
  height = 3.4)
