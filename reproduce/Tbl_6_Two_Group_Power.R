# Table 6: treatment-versus-control, conventional power and Bayes factor power
source("_helpers.R")
a <- power_grid(n = c(20, 100, 200, 500), k = c(1, 15, 30), design = "two_group", bf = FALSE)
b <- power_grid(n = c(20, 100, 200, 500), k = c(15, 30), design = "two_group", bonferroni = TRUE, bf = FALSE)
c <- power_grid(n = c(20, 40, 100), k = c(6, 15, 30), design = "two_group")
c <- c[, c("n", "k", "bf_power_ubm")]; names(c)[3] <- "BF power"
table_pdf(list("Conventional power, no correction" = a[, c("n", "k", "power")],
               "Conventional power, Bonferroni correction" = b[, c("n", "k", "power")],
               "Bayes factor power" = c),
          out_file("Tbl_6_Two_Group_Power.pdf"), "Table 6: treatment versus control")
