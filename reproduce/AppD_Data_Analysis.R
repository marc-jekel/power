# Appendix D: an illustrative data analysis (N = 17, 30 predictions), and the accumulation of evidence
source("_helpers.R")
study_x <- c(13, 11, 12, 10, 14, 11, 13,  9, 12, 10, 12, 13, 11, 10, 15, 12,  9, 11, 13, 10,
              8,  8,  9, 12, 11, 13, 10,  6,  5, 12)
a <- analyze_counts(study_x, n = 17); print(a)
x_bad <- study_x; x_bad[29] <- 0
g_bad <- analyze_counts(x_bad, n = 17)
print(g_bad[g_bad$prediction %in% c("29", "joint"), ])
table_pdf(list("Observed counts" = as.data.frame(a)[, c("prediction", "bf_h0", "bf_ha")]),
          out_file("AppD_Data_Analysis.pdf"), "Appendix D: Bayes factors of the example study")
plot_pdf(plot(a), out_file("AppD_Accumulation.pdf"), 7, 4.6)
plot_pdf(plot(g_bad), out_file("AppD_Accumulation_One_Bad.pdf"), 7, 4.6)
