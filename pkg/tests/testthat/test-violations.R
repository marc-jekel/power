# violated_predictions(): partly correct theories (exact joint BF distribution and agreement with the test)

close_to <- function(a, b, tol = 0.005) expect_lt(abs(a - b), tol)   # simulation error is about 0.001

test_that("without violations it reproduces power_grid() (one group)", {
  v <- violated_predictions(n = 20, k = 5, m = 0)
  g <- power_grid(n = 20, k = 5)
  g5 <- g[g$k == 5, ]
  expect_equal(v$p_bf, g5$bf_power_ubm, tolerance = 1e-8)
  expect_equal(v$p_test, g5$power, tolerance = 1e-10)
  expect_true(is.na(v$theta_v))
})

test_that("without violations it reproduces power_grid() (two groups, disjunction with Bonferroni)", {
  v <- violated_predictions(n = 10, k = 3, m = 0, design = "two_group", rule = "any", bonferroni = TRUE)
  g <- power_grid(n = 10, k = 3, design = "two_group", rule = "any", bonferroni = TRUE)
  g3 <- g[g$k == 3, ]
  expect_equal(v$p_bf, g3$bf_power_ubm, tolerance = 1e-6)
  expect_equal(v$p_test, g3$power, tolerance = 1e-8)
})

test_that("the four decision cells are consistent", {
  v <- violated_predictions(n = c(10, 50), k = 6, m = c(1, 2), theta_v = c(0.3, 0.45))
  expect_equal(v$agree + v$disagree, rep(1, nrow(v)), tolerance = 1e-8)
  expect_equal(v$disagree, v$bf_only + v$test_only, tolerance = 1e-12)
  expect_true(all(v$p_bf >= 0 & v$p_bf <= 1 & v$p_test >= 0 & v$p_test <= 1))
  expect_equal(nrow(v), 2 * 2 * 2)
})

test_that("it matches the manuscript's figure on a partly correct theory", {
  # 27 correct predictions (theta = 0.6), three violated: median BF at N = 100 is about 10^-21 and 10^-6
  v <- violated_predictions(n = 100, k = 30, m = 3, theta_v = c(0.2, 0.3))
  expect_equal(v$median_log10[v$theta_v == 0.2], -21, tolerance = 0.02)
  expect_equal(v$median_log10[v$theta_v == 0.3], -6, tolerance = 0.05)
  # strong violation with a large sample does not underflow to a wrong median
  big <- violated_predictions(n = 1000, k = 30, m = 3, theta_v = 0.2)
  expect_lt(big$median_log10, -200)
})

test_that("the table of decisions agrees with a simulation (one group, conjunction)", {
  set.seed(1)
  n <- 15; k <- 5; m <- 1; ta <- 0.65; tv <- 0.4; R <- 100000
  exact <- violated_predictions(n = n, k = k, m = m, theta_v = tv, theta = ta, h = 0.002)
  lbf <- function(x) pbeta(0.5 + 1e-10, x + 1, n - x + 1, lower.tail = FALSE, log.p = TRUE) - log1p(-(0.5 + 1e-10))
  X <- sapply(c(rep(ta, k - m), rep(tv, m)), function(p) rbinom(R, n, p))
  bf <- rowSums(matrix(lbf(as.vector(X)), R, k)) > log(10)
  fq <- rowSums(matrix(pbinom(as.vector(X) - 1, n, 0.5, lower.tail = FALSE) <= 0.05, R, k)) == k
  close_to(exact$p_bf, mean(bf))
  close_to(exact$p_test, mean(fq))
  close_to(exact$bf_only, mean(bf & !fq))
})

test_that("the table of decisions agrees with a simulation (disjunction with Bonferroni)", {
  set.seed(2)
  n <- 20; k <- 4; m <- 2; ta <- 0.65; tv <- 0.45; R <- 100000
  exact <- violated_predictions(n = n, k = k, m = m, theta_v = tv, theta = ta, rule = "any", bonferroni = TRUE, h = 0.002)
  lbf <- function(x) pbeta(0.5 + 1e-10, x + 1, n - x + 1, lower.tail = FALSE, log.p = TRUE) - log1p(-(0.5 + 1e-10))
  X <- sapply(c(rep(ta, k - m), rep(tv, m)), function(p) rbinom(R, n, p))
  bf <- rowSums(matrix(lbf(as.vector(X)), R, k)) > log(10)
  fq <- rowSums(matrix(pbinom(as.vector(X) - 1, n, 0.5, lower.tail = FALSE) <= 0.05 / k, R, k)) >= 1
  close_to(exact$p_test, mean(fq))
  close_to(exact$test_only, mean(!bf & fq))
  close_to(exact$agree, mean(bf == fq))
})

test_that("arguments are checked", {
  expect_error(violated_predictions(n = 20, k = 5, m = 2), "theta_v")
  expect_error(violated_predictions(n = 20, k = 5, m = 2, theta_v = 0.7), "theta0")
  expect_error(violated_predictions(n = 20, k = 5, m = 6, theta_v = 0.3), "between 0 and")
  expect_error(violated_predictions(n = 20, k = 1, m = 0), "at least 2")
  expect_error(violated_predictions(n = 20, k = 5, m = 1, theta_v = 0.1, design = "two_group", theta_ctrl = 0.05), "inside")
  expect_error(violated_predictions(n = 20, k = 5, m = 1, theta_v = 0.1, design = "two_group"), "at most")
})

test_that("plot.manypred_violations draws all blocks", {
  skip_if_not_installed("ggplot2"); skip_if_not_installed("ggtext"); skip_if_not_installed("patchwork")
  v <- violated_predictions(n = c(20, 100), k = 10, m = c(1, 3), theta_v = c(0.3, 0.45))
  p <- plot(v)
  expect_s3_class(p, "patchwork")
  for (s in c("disagree", "agree", "bf_only")) expect_s3_class(plot(v, show = s), "patchwork")
  expect_s3_class(plot(v, x_scale = "separate"), "patchwork")
  expect_s3_class(plot(v, layout = "one"), "patchwork")
  expect_s3_class(plot(v, layout = "one", show = "disagree"), "patchwork")
  expect_error(plot(v, layout = "stacked"), "should be one of")
  expect_s3_class(plot(violated_predictions(n = 20, k = 5, m = 0)), "patchwork")
})

test_that("selecting rows keeps the densities, selecting columns gives a plain data frame", {
  skip_if_not_installed("ggplot2"); skip_if_not_installed("ggtext"); skip_if_not_installed("patchwork")
  v <- violated_predictions(n = c(20, 100), k = 10, m = 2, theta_v = c(0.3, 0.45))
  w <- v[v$n == 100, ]
  expect_s3_class(w, "manypred_violations")
  expect_equal(nrow(w), 2L)
  expect_length(attr(w, "dens"), 2L)
  expect_s3_class(plot(w), "patchwork")
  cols <- v[v$n == 100, c("m", "n")]
  expect_false(inherits(cols, "manypred_violations"))
  expect_output(print(cols), "theta_v|m")
})

test_that("k can be a list: one block per k, combinations with m > k are skipped", {
  v <- violated_predictions(n = 50, k = c(5, 10), m = c(0, 3, 8), theta_v = 0.3)
  expect_equal(sort(unique(v$k)), c(5L, 10L))
  expect_false(any(v$k == 5 & v$m == 8))
  expect_true(any(v$k == 10 & v$m == 8))
  expect_s3_class(plot(v), "ggplot")
  expect_error(violated_predictions(n = 50, k = 1, m = 0), "at least 2")
})
