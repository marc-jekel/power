# Table 8: sample size for 20 joint treatment-versus-control studies
source("_helpers.R")
n8 <- find_n(target = c(0.8, 0.9, 0.95), k = 20, design = "two_group"); print(n8)
table_pdf(list(as.data.frame(n8)), out_file("Tbl_8_Two_Group_Sample_Size.pdf"),
          "Table 8: twenty joint treatment-versus-control studies")
