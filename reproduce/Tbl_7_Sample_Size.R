# Table 7: sample size for 30 joint predictions (one group)
source("_helpers.R")
n7 <- find_n(target = c(0.8, 0.9, 0.95), k = 30); print(n7)
n7h0 <- find_n(target = 0.95, k = 30, compare = "h0"); print(n7h0)
table_pdf(list("Conventional and Bayes factor power (BF(jH_A vs UBM) > tau)" = as.data.frame(n7),
               "Bayes factor power for BF(jH_A vs jH_0) > tau" = as.data.frame(n7h0)),
          out_file("Tbl_7_Sample_Size.pdf"), "Table 7: sample size for 30 joint predictions")
