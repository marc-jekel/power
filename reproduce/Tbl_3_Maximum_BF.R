# Table 3: maximum possible Bayes factors for k joint predictions (one group)
source("_helpers.R"); source("_paper_tables.R")
ceiling_bf <- function(k, n = 500) {
  g <- analyze_counts(x = rep(n, k), n = n)      # every observation a success
  g$bf_ha[g$prediction == "joint"]
}
m <- vapply(c(1, 15, 30), ceiling_bf, 1)
print(data.frame(k = c(1, 15, 30), maximum_BF = m))
# rounded down, as in the article
cells <- c(sprintf("$\\approx %d$", as.integer(round(m[1]))),
           sprintf("$\\approx %s$", big(round(m[2], -3))),
           sprintf("$>$%s", big(10^floor(log10(m[3])))))
paper_table("Tbl_3_Maximum_BF", 3, "Maximum Possible Bayes Factors for Joint Predictions", "lccc",
  c("& \\multicolumn{3}{c}{\\# Joint Predictions} \\\\", "\\cmidrule(lr){2-4}", "& $k=1$ & $k=15$ & $k=30$ \\\\", "\\midrule",
    paste("Maximum possible BF &", paste(cells, collapse = " & "), "\\\\")),
  "Each table entry is the maximal theoretically possible BF($jH_A$ vs.~$UBM$), when each $H_A:\\theta\\gg 0.5$. For $k$ many such predictions, this is $\\frac{1}{(0.5 - \\epsilon)^k}$ in `very large' samples. Maximal possible BF($jH_0$ vs.~$UBM$) are virtually identical, namely $\\frac{1}{0.5^k}$.",
  height = 2.6)
