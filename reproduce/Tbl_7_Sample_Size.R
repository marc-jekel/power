# Table 7: sample size for 30 joint predictions (one group)
source("_helpers.R"); source("_paper_tables.R")
d <- find_n(target = c(0.8, 0.9, 0.95), k = 30); print(d)
paper_table("Tbl_7_Sample_Size", 7, "Taylor's Minimum Required Sample Size for Various Required Power Levels", "clcccc",
  c(sample_size_head, sample_size_rows(d, "1")),
  "Conventional power with $\\alpha = 0.05$ and BF power for $jH_A$ versus $UBM$ at $\\tau = 10$. We consider $k$ = 30 predictions, each $H_0: \\theta \\leq 0.5, H_A: \\theta \\gg 0.5$. We use $\\theta = .6$ in all predictions, without Bonferroni-correction.",
  width = 7.6, height = 4)
