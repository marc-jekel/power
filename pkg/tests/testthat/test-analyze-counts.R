# Appendix D of the manuscript: Taylor's 30 predictions, N = 17 each.
taylor_x <- c(13, 11, 12, 10, 14, 11, 13,  9, 12, 10,
              12, 13, 11, 10, 15, 12,  9, 11, 13, 10,
               8,  8,  9, 12, 11, 13, 10,  6,  5, 12)

test_that("component Bayes factors match the paper's table of Taylor's data", {
  g <- analyze_counts(taylor_x, n = 17)
  paper <- c(1.97, 1.76, 1.90, 1.52, 1.99, 1.76, 1.97, 1.19, 1.90, 1.52,
             1.90, 1.97, 1.76, 1.52, 2.00, 1.90, 1.19, 1.76, 1.97, 1.52,
             0.81, 0.81, 1.19, 1.90, 1.76, 1.97, 1.52, 0.24, 0.10, 1.90)
  expect_equal(round(g$bf_ha[1:30], 2), paper)
})

test_that("joint Bayes factors match the paper (Appendix D)", {
  j <- analyze_counts(taylor_x, n = 17)
  j <- j[j$prediction == "joint", ]
  expect_equal(round(j$bf_ha), 19536)
  expect_equal(signif(j$bf_h0, 2), 1.1e-23)
  expect_equal(signif(j$bf_ratio, 2), 1.8e27)
})

test_that("one catastrophic prediction sinks the joint BF, as in the paper", {
  x <- taylor_x; x[29] <- 0
  g <- analyze_counts(x, n = 17)
  expect_equal(signif(g$bf_ha[29], 2), 7.6e-6)
  expect_equal(round(g$bf_ha[g$prediction == "joint"], 1), 1.5)
})

test_that("the joint row is the product of the component Bayes factors", {
  g <- analyze_counts(c(9, 12, 15), n = c(20, 25, 30))
  comp <- g[1:3, ]; joint <- g[g$prediction == "joint", ]
  expect_equal(joint$bf_h0, prod(comp$bf_h0))
  expect_equal(joint$bf_ha, prod(comp$bf_ha))
  expect_equal(joint$bf_ratio, prod(comp$bf_ratio))
  expect_equal(g$n[1:3], c(20, 25, 30))
})

test_that("the one-group Bayes factors are the closed forms", {
  g <- analyze_counts(7, n = 10)
  expect_equal(g$bf_h0[1], pbeta(0.5, 8, 4) / 0.5)
  expect_equal(g$bf_ha[1], (1 - pbeta(0.5 + 1e-10, 8, 4)) / (1 - 0.5 - 1e-10))
  # the two one-sided BFs against UBM sum to 2 (prior mass 1/2 each)
  expect_equal(g$bf_h0[1] + g$bf_ha[1], 2, tolerance = 1e-8)
})

test_that("alternative = 'less' mirrors alternative = 'greater'", {
  up <- analyze_counts(c(13, 6), n = 17, alternative = "greater")
  dn <- analyze_counts(c(17 - 13, 17 - 6), n = 17, alternative = "less")
  expect_equal(dn$bf_ha, up$bf_ha, tolerance = 1e-8)
  expect_equal(dn$bf_h0, up$bf_h0, tolerance = 1e-8)
})

test_that("theta0 and alternative can differ per prediction", {
  g <- analyze_counts(c(15, 15), n = 20, theta0 = c(0.5, 0.75))
  expect_gt(g$bf_ha[1], g$bf_ha[2])   # 15/20 is unremarkable against 0.75
})

# ---- two-group ---------------------------------------------------------------

test_that("the two-group one-sided BFs against UBM sum to 2", {
  g <- analyze_counts(x_ctrl = c(8, 10), n_ctrl = 20, x_exp = c(15, 11), n_exp = 20,
                      design = "two_group")
  expect_equal(g$bf_h0[1:2] + g$bf_ha[1:2], c(2, 2), tolerance = 1e-3)
  expect_gt(g$bf_ha[1], g$bf_ha[2])   # 8 vs 15 is stronger than 10 vs 11
})

test_that("the two-group BF agrees with the matrix engine used for power", {
  g <- analyze_counts(x_ctrl = 8, n_ctrl = 20, x_exp = 15, n_exp = 20, design = "two_group")
  m <- bf_two_group_matrix(8, 15, 20, 1e-10, .GE)
  expect_equal(g$bf_ha[1], m[1, 1], tolerance = 1e-3)
})

test_that("group sizes may differ, and the joint row multiplies", {
  g <- analyze_counts(x_ctrl = c(5, 12), n_ctrl = c(10, 30), x_exp = c(8, 22), n_exp = c(12, 25),
                      design = "two_group")
  expect_equal(g$bf_ha[3], prod(g$bf_ha[1:2]))
  expect_equal(names(g)[2:5], c("x_ctrl", "n_ctrl", "x_exp", "n_exp"))
})

# ---- input handling ---------------------------------------------------------

test_that("impossible counts and missing arguments are errors, not silent NAs", {
  expect_error(analyze_counts(c(3, 30), n = 20), "whole numbers between 0")
  expect_error(analyze_counts(-1, n = 20), "whole numbers between 0")
  expect_error(analyze_counts(2.5, n = 20), "whole numbers between 0")
  expect_error(analyze_counts(5, n = 0), "at least 1")
  expect_error(analyze_counts(5), "needs `x` and `n`")
  expect_error(analyze_counts(x = 5, n = 10, design = "two_group"), "needs `x_ctrl`")
  expect_error(analyze_counts(x_ctrl = 1:2, n_ctrl = 10, x_exp = 1, n_exp = 10,
                              design = "two_group"), "same length")
  expect_error(analyze_counts(5, n = 10, theta0 = 1), "strictly between")
  expect_error(analyze_counts(5, n = 10, alternative = "both"), "greater")
  expect_error(analyze_counts(5, n = c(10, 12)), "length 1 or one value")
})

test_that("the result prints, also after subsetting", {
  g <- analyze_counts(c(5, 7), n = 10)
  expect_s3_class(g, "manypred_counts")
  expect_output(print(g), "manypred_counts")
  expect_no_error(capture.output(print(g[, c("prediction", "bf_ha")])))
})

test_that("epsilon moves the alternative's boundary away from theta0 (visible at a large epsilon)", {
  # greater: H0 is theta <= 0.5, HA is theta >= 0.5 + epsilon
  up <- analyze_counts(7, n = 10, epsilon = 0.05)
  expect_equal(up$bf_h0[1], pbeta(0.5, 8, 4) / 0.5)
  expect_equal(up$bf_ha[1], (1 - pbeta(0.55, 8, 4)) / (1 - 0.55))
  # less: H0 is theta >= 0.5, HA is theta <= 0.5 - epsilon
  dn <- analyze_counts(3, n = 10, epsilon = 0.05, alternative = "less")
  expect_equal(dn$bf_h0[1], (1 - pbeta(0.5, 4, 8)) / 0.5)
  expect_equal(dn$bf_ha[1], pbeta(0.45, 4, 8) / 0.45)
})

test_that("epsilon shifts the cutoff of the two-group difference too", {
  g0 <- analyze_counts(x_ctrl = 8, n_ctrl = 20, x_exp = 15, n_exp = 20, design = "two_group",
                       epsilon = 0.001)
  g1 <- analyze_counts(x_ctrl = 8, n_ctrl = 20, x_exp = 15, n_exp = 20, design = "two_group",
                       epsilon = 0.3)
  expect_equal(g0$bf_h0[1], g1$bf_h0[1])              # the Null does not move
  expect_gt(abs(g0$bf_ha[1] - g1$bf_ha[1]), 0.05)      # the alternative does
  m <- bf_two_group_single(8, 15, 20, 20, 0.3, .GE)
  expect_equal(g1$bf_ha[1], m)
})
