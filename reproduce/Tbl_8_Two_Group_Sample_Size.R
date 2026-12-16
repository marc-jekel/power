# Table 8: sample size for 20 joint treatment-versus-control studies
source("_helpers.R"); source("_paper_tables.R")
d <- find_n(target = c(0.8, 0.9, 0.95), k = 20, design = "two_group"); print(d)
paper_table("Tbl_8_Two_Group_Sample_Size", 8, "Minimum Required Sample Size for Twenty Joint Treatment-versus-Control Studies", "clcccc",
  c(sample_size_head, sample_size_rows(d, "auto")),
  "$k = 20$ joint predictions, 2 groups per prediction, $H_0: \\theta_t\\leq \\theta_c, H_A: \\theta_t \\gg \\theta_c$, $\\theta_c = 0.5, \\theta_t = 0.6$ in all predictions, with $\\alpha = 0.05$ and $\\tau = 10$. Total sample size: $N \\times 2 \\times 20$, without Bonferroni correction.",
  width = 7.6, height = 4)
