# Appendix D (Table 9): an illustrative data analysis (N = 17, 30 predictions): component Bayes factors
source("_helpers.R"); source("_paper_tables.R")
study_x <- c(13, 11, 12, 10, 14, 11, 13,  9, 12, 10, 12, 13, 11, 10, 15, 12,  9, 11, 13, 10,
              8,  8,  9, 12, 11, 13, 10,  6,  5, 12)
a <- analyze_counts(study_x, n = 17); print(a)
bf <- sprintf("%.2f", a$bf_ha[seq_len(30)])
body <- vapply(1:10, function(i) paste(vapply(c(i, i + 10, i + 20), function(j) sprintf("%d & %d & %s", j, study_x[j], bf[j]), ""), collapse = " & & "), "")
paper_table("AppD_Data_Analysis", 9, "Component Bayes Factors for Taylor's 30 Joint Predictions ($N = 17$ per Prediction)", "ccccccccccc",
  c("Pred. & $n$ & $BF$ & \\phantom{blablabla} & Pred. & $n$ & $BF$ & \\phantom{blablabla} & Pred. & $n$ & $BF$ \\\\", "\\midrule", paste(body, "\\\\")),
  sprintf("$n$ = number of successes out of $N=17$ many participants. BF is BF($H_A$ vs. $UBM$). Each prediction is of the form $H_0 : \\theta \\leq 0.5$, $H_A : \\theta \\gg 0.5$. The sample size of $N=17$ per prediction was chosen to achieve 95\\%% Bayes factor power for selecting $jH_A$ over $UBM$ at $\\tau = 10$, when $jH_A$ holds with each $\\theta_A =0.6$, per Table~7. Predictions 21, 22, 28, and 29 show component Bayes factors below 1, indicating some evidence against $H_A$ for those specific predictions. The joint Bayes factor across all 30 predictions, $BF(jH_A \\text{ vs. } UBM)$, is the product of the 30 component Bayes factors shown here and equals approximately %s.", big(round(a$bf_ha[a$prediction == "joint"]))),
  height = 5.2)
