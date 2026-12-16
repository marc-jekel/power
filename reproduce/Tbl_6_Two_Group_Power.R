# Table 6: treatment-versus-control, conventional power and Bayes factor power
source("_helpers.R"); source("_paper_tables.R")
n <- c(20, 100, 200, 500)
a <- power_grid(n = n, k = c(1, 15, 30), design = "two_group", bf = FALSE)
b <- power_grid(n = n, k = c(15, 30), design = "two_group", bonferroni = TRUE, bf = FALSE)
n2 <- c(20, 40, 100); ks <- c(6, 15, 30)
g <- power_grid(n = n2, k = ks, design = "two_group")
print(a[, c("n", "k", "power")]); print(b[, c("n", "k", "power")]); print(g[, c("n", "k", "bf_power_ubm")])
get <- function(d, n, k) f_power(d$power[d$n == n & d$k == k])
top <- vapply(n, function(i) paste(paste0("$N=$", i), get(a, i, 1), get(a, i, 15), get(a, i, 30), get(b, i, 15), get(b, i, 30), sep = " & "), "")
bottom <- vapply(n2, function(i) { d <- g[g$n == i, ]; paste(paste0("$N=$", i), paste(f_prob(d$bf_power_ubm[match(ks, d$k)]), collapse = " & "), "&", sep = " & ") }, "")
paper_table("Tbl_6_Two_Group_Power", 6, "Deteriorating Power (top) and Increasing Bayes Factor Power (bottom) with Multiple Treatment-vs-Control Conditions", "lccccc",
  c("\\multicolumn{6}{@{}l}{\\textit{Conventional power ($\\alpha = 0.05$)}} \\\\[3pt]",
    "$N$ per Prediction & $k=1$ & \\multicolumn{2}{c}{Without Bonferroni Correction} & \\multicolumn{2}{c}{With Bonferroni Correction} \\\\",
    "\\cmidrule(lr){3-4} \\cmidrule(lr){5-6}", "& & $k=15$ & $k=30$ & $k=15$ & $k=30$ \\\\", "\\midrule",
    paste(top, "\\\\"), "\\midrule",
    "\\multicolumn{6}{@{}l}{\\textit{Bayes factor power (BF($jH_A$~vs.~$UBM) > 10$)}} \\\\[3pt]",
    "$N$ per Prediction & $k=6$ & $k=15$ & $k=30$ & & \\\\", "\\cmidrule(lr){2-4}", paste(bottom, "\\\\")),
  "Each table entry in the top section is the statistical power to reject $H_0: \\theta_t\\leq \\theta_c$ in all (1,~15,~or~30) conditions. Each entry in the bottom section is the Bayes factor power, here, the probability of obtaining BF($jH_a$~vs.~$UBM$)~$>~10$ for a given sample size. We assume that every $H_A$ holds with parameters values $\\theta_{c,A} = 0.5, \\theta_{t,A} = 0.6$ in each condition. Columns consider different numbers $k$ of predictions. Rows consider different sample sizes $N$ (per prediction).",
  width = 8, height = 5.2)
