test_that("power_grid reproduces Table 1 (conventional power, with and without Bonferroni)", {
  n <- c(20, 100, 200, 500); k <- c(1, 15, 30)
  for (bon in c(FALSE, TRUE)) {
    g <- power_grid(n, k, bonferroni = bon, bf = FALSE)
    expect_equal(nrow(g), length(n) * length(k))
    expected <- unlist(lapply(n, function(ni) vapply(k, function(ki) joint_power(ni, ki, bon), numeric(1))))
    expect_equal(g$power, expected)
  }
  g <- power_grid(500, c(15, 30), bonferroni = TRUE, bf = FALSE)
  expect_equal(round(g$power, 2), c(0.56, 0.13))
})

test_that("power_grid reproduces Table 5 (BF power) with the paper's epsilon", {
  g <- power_grid(n = c(5, 10, 20, 100), k = c(6, 15, 30))
  paper <- c(.10, .32, .47,  .19, .56, .78,  .39, .85, .98,  .97, NA, NA)
  ok <- !is.na(paper)
  expect_equal(round(g$bf_power_ubm[ok], 2), paper[ok])
  expect_gt(min(g$bf_power_ubm[!ok]), 0.995)
})

test_that("power_grid reproduces the median BFs of Table 4 (h = 0.002)", {
  skip_on_cran()
  g <- power_grid(n = c(5, 10), k = c(6, 15, 30), h = 0.002, bf = TRUE)
  cell <- function(n, k, col) g[[col]][g$n == n & g$k == k]
  expect_equal(signif(cell(5, 6, "median_bf_h0"), 2), 0.020)
  expect_equal(signif(cell(10, 6, "median_bf_h0"), 3), 0.00466)
  expect_equal(signif(cell(5, 30, "median_bf_ha"), 3), 7.34)
  expect_equal(signif(cell(10, 30, "median_bf_ha"), 3), 165)
  expect_equal(signif(cell(5, 6, "median_bf_ratio"), 2), 66)
  expect_equal(signif(cell(10, 6, "median_bf_ratio"), 3), 612)
})

test_that("power_grid reproduces Table 6 for the two-group design", {
  g <- power_grid(n = c(20, 40), k = c(6, 15, 30), design = "two_group")
  expect_equal(round(g$bf_power_ubm, 2), c(.20, .55, .77, .39, .84, .97))
  g1 <- power_grid(n = 20, k = c(1, 15, 30), design = "two_group", bf = FALSE)
  expect_equal(round(g1$power[1], 2), 0.18)
  expect_below_tightest(g1$power[2], 11)
  expect_below_tightest(g1$power[3], 22)
  gb <- power_grid(n = 20, k = c(15, 30), design = "two_group", bonferroni = TRUE, bf = FALSE)
  expect_below_tightest(gb$power[1], 21)
  expect_below_tightest(gb$power[2], 52)
})

test_that("power is computed once: it equals what the lifted app code computes", {
  # The Bonferroni rule lives in joint_power_cumulative(); the app functions keep
  # their own copy. They must agree in both designs, with and without correction.
  for (bon in c(FALSE, TRUE)) {
    cols <- make_columns("one_group", 6, 0.6, 0.5, NA, NA, NA, "greater", 1e-10)
    p <- list(n_cols = 6, n_value = 25, log_thr = log(10), n_draw = 0L, conv_h = 0.01,
              cols = cols, use_bonferroni = bon, alpha = 0.05)
    expect_equal(joint_power_cumulative("one_group", cols, 25, 0.05, bon, 1e-12),
                 compute_row_one_group(p)$power_values)

    cols2 <- make_columns("two_group", 5, NA, NA, 0.5, 0.6, 0, "greater", 1e-10)
    p2 <- list(n_cols = 5, n_value = 15, log_thr = log(10), n_draw = 0L, conv_h = 0.01,
               cols = cols2, use_bonferroni = bon, alpha = 0.05, w_tol = 1e-12,
               quad_G = "auto")
    expect_equal(joint_power_cumulative("two_group", cols2, 15, 0.05, bon, 1e-12),
                 compute_row_two_group(p2)$power_values)
  }
})

test_that("per-prediction settings are read in order", {
  g <- power_grid(30, k = c(1, 3), theta = c(0.6, 0.7, 0.8), bf = FALSE)
  p <- exact_binom_power(30, c(0.6, 0.7, 0.8)[1])
  expect_equal(g$power[1], p)
  expect_equal(g$power[2], prod(vapply(c(0.6, 0.7, 0.8), function(t) exact_binom_power(30, t), numeric(1))))
})

test_that("alternative = 'less' mirrors alternative = 'greater'", {
  up <- power_grid(20, c(2, 4), theta = 0.6, alternative = "greater")
  dn <- power_grid(20, c(2, 4), theta = 0.4, alternative = "less")
  expect_equal(dn$power, up$power)
  expect_equal(dn$bf_power_ubm, up$bf_power_ubm, tolerance = 1e-8)
})

test_that("epsilon does not move the reported results", {
  a <- power_grid(c(5, 20), c(6, 15), epsilon = 1e-10)
  b <- power_grid(c(5, 20), c(6, 15), epsilon = 1e-6)
  expect_equal(a$power, b$power)
  expect_equal(a$bf_power_ubm, b$bf_power_ubm)
  expect_equal(a$median_bf_ha, b$median_bf_ha, tolerance = 1e-3)
})

test_that("power_grid validates its input", {
  expect_error(power_grid(0, 3), "whole numbers")
  expect_error(power_grid(10, 1.5), "whole numbers")
  expect_error(power_grid(10, 3, theta = 1.2), "theta")
  expect_error(power_grid(10, 3, theta = c(0.6, 0.7)), "length 1 or one value")
  expect_error(power_grid(10, 3, alternative = "both"), "greater")
  expect_error(power_grid(10, 3, bonferroni = NA), "TRUE or FALSE")
  expect_error(power_grid(10, 3, epsilon = 0), "epsilon")
  expect_error(power_grid(10, 3, alpha = 1), "alpha")
  expect_error(power_grid(10, 3, theta0 = 1), "strictly between")
})

test_that("the result prints, also after subsetting", {
  g <- power_grid(10, c(2, 4), bf = FALSE)
  expect_s3_class(g, "manypred_grid")
  expect_output(print(g), "manypred_grid")
  expect_no_error(capture.output(print(g[, c("n", "k")])))
})

test_that("the boundary rule puts the Null at theta0 and the alternative epsilon beyond it", {
  up <- make_columns("one_group", 2, 0.6, 0.5, NA, NA, NA, "greater", 1e-3)[[1]]
  expect_equal(up$h0_ref, 0.5)
  expect_equal(up$h1_ref, 0.501)
  expect_identical(up$h0_relation, .LE)
  expect_identical(up$h1_relation, .GE)

  dn <- make_columns("one_group", 2, 0.4, 0.5, NA, NA, NA, "less", 1e-3)[[1]]
  expect_equal(dn$h0_ref, 0.5)
  expect_equal(dn$h1_ref, 0.499)
  expect_identical(dn$h0_relation, .GE)
  expect_identical(dn$h1_relation, .LE)

  tg <- make_columns("two_group", 1, NA, NA, 0.5, 0.6, 0, "greater", 1e-3)[[1]]
  expect_equal(c(tg$p_ctrl, tg$p_exp, tg$h0_ref, tg$h1_ref), c(0.5, 0.6, 0, 0.001))
})
