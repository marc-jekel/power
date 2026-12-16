# Figure 6 and the appendix figures: 30 predictions, of which m are violated; exact distribution of the joint Bayes factor
source("_helpers.R"); source("_paper_figures.R")
for (m in c(3, 5, 15)) {
  v <- violated_predictions(n = c(20, 100, 200, 500, 1000), k = 30, m = m, theta_v = c(0.2, 0.3, 0.4, 0.45))
  cat("\n", m, "violated predictions, N = 100\n")
  print(v[v$n == 100, c("m", "theta_v", "n", "median_log10", "p_bf", "agree", "disagree")])
  paper_violations(v, out_file(sprintf("Fig_Violated_Predictions_m%02d.pdf", m)), height = if (m == 3) 6.5 else 7.5)
}
