# Runs every script; results go to the folder "results" (about 1 minute on a laptop)
scripts <- c("Tbl_1_Conventional_Power", "Tbl_3_Maximum_BF", "Tbl_4_Median_BF", "Tbl_5_BF_Power",
             "Fig_Curves_Heatmap", "Fig_BF_Distribution", "Fig_Violated_Predictions",
             "Tbl_6_Two_Group_Power", "Tbl_7_Sample_Size", "Tbl_8_Two_Group_Sample_Size", "AppD_Data_Analysis")
dir.create("results/console", recursive = TRUE, showWarnings = FALSE)
for (s in scripts) {
  t0 <- Sys.time()
  sink(file.path("results/console", paste0(s, ".txt")), split = TRUE)
  tryCatch(source(paste0(s, ".R"), echo = FALSE), finally = sink())
  cat(sprintf("%-32s %5.1f s\n", s, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
