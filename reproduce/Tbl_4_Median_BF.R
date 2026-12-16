# Table 4: median Bayes factors (one group); the article uses the finer bin size h = 0.002
source("_helpers.R"); source("_paper_tables.R")
n <- c(5, 10, 20, 100); ks <- c(6, 15, 30)
g <- power_grid(n = n, k = ks, h = 0.002)
print(g[, c("n", "k", "median_bf_h0", "median_bf_ha", "median_bf_ratio")])
f_h0 <- function(v) if (v < 0.001) lt10(v) else if (v < 0.01) formatC(v, format = "f", digits = 5) else formatC(v, format = "f", digits = 3)
f_ha <- function(v) if (v >= 1e4) sprintf("$>10^{%d}$", as.integer(floor(log10(v)))) else if (v >= 1000) big(signif(v, 3)) else format(signif(v, 3), scientific = FALSE)
f_ratio <- function(v) if (v >= 1e4) sprintf("$>10^{%d}$", as.integer(floor(log10(v)))) else big(round(v))
row <- function(i) {
  d <- g[g$n == i, ]; d <- d[match(ks, d$k), ]
  paste(paste0("$N=$ ", i), paste(vapply(d$median_bf_h0, f_h0, ""), collapse = " & "), "",
        paste(vapply(d$median_bf_ha, f_ha, ""), collapse = " & "), "",
        paste(vapply(d$median_bf_ratio, f_ratio, ""), collapse = " & "), sep = " & ")
}
k3 <- "\\multicolumn{3}{c}{\\# Joint Predictions}"
paper_table("Tbl_4_Median_BF", 4, "Ballooning Median Bayes Factors with Multiple Predictions", "cccccccccccc",
  c("Sample Size & \\multicolumn{3}{c}{$jH_0$ vs. $UBM$} & & \\multicolumn{3}{c}{$jH_A$ vs. $UBM$} & & \\multicolumn{3}{c}{$jH_A$ vs.~$jH_0$}\\\\",
    "\\cmidrule(lr){2-4} \\cmidrule(lr){6-8} \\cmidrule(lr){10-12}",
    paste("per &", k3, "& &", k3, "& &", k3, "\\\\"), "\\cmidrule(lr){2-4} \\cmidrule(lr){6-8} \\cmidrule(lr){10-12}",
    "Condition & $k=$6 & $k=$ 15 & $k=$ 30 & & $k=$ 6 & $k=$ 15 & $k=$ 30 & & $k=$ 6 & $k=$ 15 & $k=$ 30 \\\\", "\\midrule",
    paste(vapply(n, row, ""), "\\\\")),
  "Each table entry is the median Bayes factor (BF) for the comparison of two competing hypotheses listed at the top when drawing a data sample from a population where $jH_A$ holds with each $\\theta_A =0.6$ across $k =$ 6, 15, or 30 joint predictions. The label $UBM$ denotes the unconstrained baseline model. Rows consider different sample sizes $N$ (per prediction). All values were computed analytically using a convolution bin size of $h = 0.002$.",
  width = 9.5, height = 3.5)
