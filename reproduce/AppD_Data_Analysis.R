# Appendix D: an illustrative data analysis (N = 17, 30 predictions): component Bayes factors
source("_helpers.R")
study_x <- c(13, 11, 12, 10, 14, 11, 13,  9, 12, 10, 12, 13, 11, 10, 15, 12,  9, 11, 13, 10,
              8,  8,  9, 12, 11, 13, 10,  6,  5, 12)
a <- analyze_counts(study_x, n = 17); print(a)
table_pdf(list("Observed counts" = as.data.frame(a)[, c("prediction", "bf_h0", "bf_ha")]),
          out_file("AppD_Data_Analysis.pdf"), "Appendix D: Bayes factors of the example study")
