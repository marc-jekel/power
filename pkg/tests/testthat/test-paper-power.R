# Table 1 of the manuscript (tab:powerplay): conventional joint power for k
# one-sided binomial tests, theta_0 = 0.5, theta_A = 0.6, alpha = 0.05.

test_that("single-prediction power matches the paper", {
  expect_equal(round(joint_power(20, 1), 2), 0.13)
  expect_equal(round(joint_power(100, 1), 2), 0.62)
  expect_equal(round(joint_power(200, 1), 2), 0.86)
  expect_equal(round(joint_power(500, 1), 3), 0.998)
})

test_that("joint power without Bonferroni matches the paper", {
  expect_below_tightest(joint_power(20, 15), 13)
  expect_below_tightest(joint_power(20, 30), 27)
  expect_equal(round(joint_power(100, 15), 5), 0.00082)
  expect_below_tightest(joint_power(100, 30), 6)
  expect_equal(round(joint_power(200, 15), 2), 0.10)
  expect_equal(round(joint_power(200, 30), 2), 0.01)
  expect_equal(round(joint_power(500, 15), 2), 0.97)
  expect_equal(round(joint_power(500, 30), 2), 0.94)
})

test_that("joint power with Bonferroni matches the paper", {
  expect_below_tightest(joint_power(20, 15, bonferroni = TRUE), 26)
  expect_below_tightest(joint_power(20, 30, bonferroni = TRUE), 53)
  expect_below_tightest(joint_power(100, 15, bonferroni = TRUE), 9)
  expect_below_tightest(joint_power(100, 30, bonferroni = TRUE), 26)
  expect_equal(round(joint_power(200, 15, bonferroni = TRUE), 5), 0.00007)
  expect_below_tightest(joint_power(200, 30, bonferroni = TRUE), 11)
  expect_equal(round(joint_power(500, 15, bonferroni = TRUE), 2), 0.56)
  expect_equal(round(joint_power(500, 30, bonferroni = TRUE), 2), 0.13)
})

test_that("Bonferroni gives every test alpha / k, not alpha / test index", {
  k <- 5
  per_test <- exact_binom_power(50, 0.6, alpha = 0.05 / k)
  expect_equal(joint_power(50, k, bonferroni = TRUE), per_test^k)
  sequential <- prod(vapply(seq_len(k), function(i) {
    exact_binom_power(50, 0.6, alpha = 0.05 / i)
  }, numeric(1)))
  expect_false(isTRUE(all.equal(joint_power(50, k, bonferroni = TRUE), sequential)))
})
