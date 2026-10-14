# ---- the search routines on synthetic power curves ---------------------------

test_that("nf_search finds the smallest n on a monotone curve", {
  step <- function(n) if (n >= 37) 0.9 else 0.1
  expect_equal(nf_search(step, 100, 1L, 0.5), 37L)
  expect_equal(nf_search(step, 37, 1L, 0.5), 37L)
  expect_true(is.na(nf_search(step, 36, 1L, 0.5)))
  expect_true(is.na(nf_search(function(n) NA_real_, 50, 1L, 0.5)))
})

test_that("nf_search finds N when power rises and then falls again (not monotone in N)", {
  # e.g. an assumed effect outside H_A: support reaches the target at moderate N
  # but is back near zero at the largest N that is checked first
  hump <- function(n) if (n >= 40 && n <= 300) 0.9 else 0.1
  expect_equal(nf_search(hump, 50000, 1L, 0.5), 40L)
  expect_true(is.na(nf_search(function(n) 0.1, 50000, 1L, 0.5)))
})

test_that("scan_first finds the smallest N even if the target is also met at max N", {
  # power is above the target at the largest N, but there is an earlier window
  two_windows <- function(n) if ((n >= 40 && n <= 300) || n >= 1000) 0.9 else 0.1
  expect_equal(nf_search(two_windows, 50000, 1L, 0.5, scan_first = TRUE), 40L)
  # on a monotone curve it gives the same answer as the plain search
  step <- function(n) if (n >= 613) 0.9 else 0.1
  expect_equal(nf_search(step, 5000, 1L, 0.5, scan_first = TRUE), nf_search(step, 5000, 1L, 0.5))
})

test_that("parallel and serial searches agree", {
  skip_on_os("windows")
  skip_on_cran()
  step <- function(n) if (n >= 613) 0.9 else 0.1
  expect_equal(nf_search(step, 5000, 2L, 0.5), nf_search(step, 5000, 1L, 0.5))
})

test_that("nf_stabilize moves past dips and reports the adjustment", {
  # power at odd n is 0.9, at even n below 25 it is 0.7, from 25 on it is 0.9
  saw <- function(n) if (n >= 25 || n %% 2 == 1) 0.9 else 0.7
  res <- nf_stabilize(11L, saw, 100, 0.8)
  expect_equal(res$n, 25L)
  expect_true(res$adjusted)

  flat <- function(n) 0.9
  res <- nf_stabilize(11L, flat, 100, 0.8)
  expect_equal(res$n, 11L)
  expect_false(res$adjusted)

  expect_true(is.na(nf_stabilize(NA_integer_, flat, 100, 0.8)$n))
})

# ---- find_n against the manuscript --------------------------------------------

test_that("Table 7: Bayes factor sample sizes and achieved power match the paper", {
  g <- find_n(target = c(0.8, 0.9, 0.95), k = 30)
  bf <- g[g$method == "bf_ubm", ]
  expect_equal(bf$n, c(11, 14, 17))
  expect_equal(round(bf$power * 100, 2), c(81.78, 90.42, 95.15))
  expect_equal(bf$total_n, c(330, 420, 510))
  expect_false(any(bf$adjusted))
})

test_that("Table 7: 4 participants per prediction suffice against jH0 (Appendix)", {
  g <- find_n(target = 0.95, k = 30, compare = "h0")
  bf <- g[g$method == "bf_h0", ]
  expect_equal(bf$n, 4)
  expect_equal(bf$total_n, 120)
  expect_gt(bf$power, 0.95)
})

test_that("conventional n is the smallest n whose next 10 sample sizes all reach the target", {
  n <- 1:700
  p <- vapply(n, function(i) joint_power(i, 30), numeric(1))
  for (tg in c(0.8, 0.9, 0.95)) {
    ok <- vapply(n, function(i) all(p[i:min(i + 10, 700)] >= tg), logical(1))
    g <- find_n(target = tg, k = 30, bf = FALSE)
    expect_equal(g$n, n[which(ok)[1]], info = paste("target", tg))
    expect_equal(g$power, p[g$n])
    expect_equal(g$total_n, g$n * 30)
  }
})

test_that("conventional n for Taylor's 30 predictions matches the (corrected) paper's Table 7", {
  # An earlier version of the manuscript's Table 7 instead reported 417 / 475 /
  # 523 - the *second* crossing of the sawtooth power curve, not the first and
  # not a stable one (power dips below the target again within the next few
  # sample sizes). The paper was corrected to the stability-checked values:
  g <- find_n(target = c(0.8, 0.9, 0.95), k = 30, bf = FALSE)
  expect_equal(g$n, c(421, 482, 527))
  expect_true(all(g$adjusted))
  # ... and the pre-correction values are indeed crossings whose power is not stable
  for (i in 1:3) {
    tg <- c(0.8, 0.9, 0.95)[i]; np <- c(417, 475, 523)[i]
    expect_gte(joint_power(np, 30), tg)
    expect_lt(joint_power(np - 1, 30), tg)
    expect_true(any(vapply(np + 1:10, function(m) joint_power(m, 30) < tg, logical(1))))
  }
})

test_that("Table 8: two-group conventional sample sizes match the paper", {
  g <- find_n(target = c(0.8, 0.9, 0.95), k = 20, design = "two_group", bf = FALSE)
  expect_equal(g$n, c(756, 876, 979))
  expect_equal(g$total_n, c(30240, 35040, 39160))
  expect_equal(round(g$power * 100, 1), c(80.1, 90.0, 95.0))
  expect_false(any(g$adjusted))
})

test_that("Table 8: two-group Bayes factor sample size matches the paper (80%)", {
  skip_on_cran()
  g <- find_n(target = 0.8, k = 20, design = "two_group")
  expect_equal(g$n, c(756, 29))
  expect_equal(g$total_n, c(30240, 1160))
  expect_equal(round(g$power[2] * 100, 1), 81.0)
  expect_equal(round(g$ratio[1]), 26)
})

# ---- behaviour ----------------------------------------------------------------

test_that("Bonferroni raises the conventional sample size, using alpha / k", {
  plain <- find_n(0.8, k = 5, bf = FALSE)
  bon <- find_n(0.8, k = 5, bonferroni = TRUE, bf = FALSE)
  expect_gt(bon$n, plain$n)
  expect_equal(bon$power, joint_power(bon$n, 5, bonferroni = TRUE))
})

test_that("vectors of k and target give one row per combination, in order", {
  g <- find_n(target = c(0.9, 0.8), k = c(5, 2), bf = FALSE)
  expect_equal(g$k, c(2, 2, 5, 5))
  expect_equal(g$target, c(0.8, 0.9, 0.8, 0.9))
  expect_true(all(g$method == "conventional"))
  expect_true(all(is.na(g$ratio)))
})

test_that("an unreachable target gives NA, not an error", {
  g <- find_n(target = 0.99, k = 1, max_n = 10)
  expect_true(all(is.na(g$n)))
  expect_true(all(is.na(g$power)))
  expect_true(all(is.na(g$ratio)))
})

test_that("parallel Bayes factor search gives the same answer as serial", {
  skip_on_os("windows")
  skip_on_cran()
  serial <- find_n(0.8, k = 6, cores = 1)
  par <- find_n(0.8, k = 6, cores = 2)
  expect_equal(par$n, serial$n)
  expect_equal(par$power, serial$power)
})

test_that("find_n validates its input", {
  expect_error(find_n(0, k = 3), "strictly between")
  expect_error(find_n(1, k = 3), "strictly between")
  expect_error(find_n(c(0.5, NA), k = 3), "strictly between")
  expect_error(find_n(0.8, k = 0), "whole numbers")
  expect_error(find_n(0.8, k = 3, max_n = c(10, 20)), "single number")
  expect_error(find_n(0.8, k = 3, cores = 0), "cores")
  expect_error(find_n(0.8, k = 3, bonferroni = NA), "TRUE or FALSE")
})

test_that("the result prints, also after subsetting", {
  g <- find_n(0.8, k = 3, bf = FALSE)
  expect_s3_class(g, "manypred_n")
  expect_output(print(g), "manypred_n")
  expect_no_error(capture.output(print(g[, c("k", "n")])))
})
