# Table 6 of the manuscript (tab:power2play): treatment vs control,
# theta_c = 0.5, theta_t = 0.6, equal group sizes N per group.

test_that("single-prediction two-group power matches the paper", {
  expect_equal(round(joint_power_2g(20, 1), 2), 0.18)
  expect_equal(round(joint_power_2g(100, 1), 2), 0.42)
  expect_equal(round(joint_power_2g(200, 1), 2), 0.64)
  expect_equal(round(joint_power_2g(500, 1), 2), 0.94)
})

test_that("joint two-group power without Bonferroni matches the paper", {
  expect_below_tightest(joint_power_2g(20, 15), 11)
  expect_below_tightest(joint_power_2g(20, 30), 22)
  expect_below_tightest(joint_power_2g(100, 15), 5)
  expect_below_tightest(joint_power_2g(100, 30), 11)
  expect_equal(round(joint_power_2g(200, 15), 4), 0.0012)
  expect_below_tightest(joint_power_2g(200, 30), 5)
  expect_equal(round(joint_power_2g(500, 15), 2), 0.40)
  expect_equal(round(joint_power_2g(500, 30), 2), 0.16)
})

test_that("joint two-group power with Bonferroni matches the paper", {
  expect_below_tightest(joint_power_2g(20, 15, bonferroni = TRUE), 21)
  expect_below_tightest(joint_power_2g(20, 30, bonferroni = TRUE), 52)
  expect_below_tightest(joint_power_2g(100, 15, bonferroni = TRUE), 14)
  expect_below_tightest(joint_power_2g(100, 30, bonferroni = TRUE), 34)
  expect_below_tightest(joint_power_2g(200, 15, bonferroni = TRUE), 8)
  expect_below_tightest(joint_power_2g(200, 30, bonferroni = TRUE), 21)
  expect_equal(round(joint_power_2g(500, 15, bonferroni = TRUE), 3), 0.003)
  expect_below_tightest(joint_power_2g(500, 30, bonferroni = TRUE), 6)
})

test_that("two-group BF power matches the paper (tau = 10)", {
  paper <- data.frame(
    n = c(20, 20, 20, 40, 40, 40, 100),
    k = c(6, 15, 30, 6, 15, 30, 6),
    power = c(.20, .55, .77, .39, .84, .97, .80)
  )
  for (i in seq_len(nrow(paper))) {
    expect_equal(round(bf_power_2g(paper$n[i], paper$k[i]), 2), paper$power[i],
                 info = sprintf("N = %d, k = %d", paper$n[i], paper$k[i]))
  }
})

test_that("two-group BF power is essentially 1 where the paper reports ~1", {
  skip_on_cran()
  expect_gt(bf_power_2g(100, 15), 0.995)
  expect_gt(bf_power_2g(100, 30), 0.995)
})

# ---- structural checks on the two-group core ---------------------------------

test_that("the two one-sided BFs against UBM at cutoff 0 sum to 2", {
  kc <- c(3, 10, 17); ke <- c(2, 12, 18)
  ge <- bf_two_group_matrix(kc, ke, 20, 0, GE)
  le <- bf_two_group_matrix(kc, ke, 20, 0, LE)
  expect_equal(ge + le, matrix(2, 3, 3), tolerance = 1e-3)
})

test_that("the single-pair BF agrees with the matrix BF at equal group sizes", {
  m <- bf_two_group_matrix(4, 9, 15, 0, GE)
  s <- bf_two_group_single(4, 9, 15, 15, 0, GE)
  expect_equal(m[1, 1], s, tolerance = 1e-3)
})

test_that("two-group atom weights are a probability distribution", {
  at <- single_pred_2grp_atoms(15, 0.5, 0.6, 0, LE, 0, GE)
  expect_equal(sum(at$w), 1, tolerance = 1e-9)
  expect_length(at$w, length(at$kc) * length(at$ke))
})

test_that("two-group power responds to effect size and group sizes", {
  expect_gt(two_group_power_exact(50, 50, 0.5, 0.8), two_group_power_exact(50, 50, 0.5, 0.6))
  expect_gt(two_group_power_exact(100, 100, 0.5, 0.6), two_group_power_exact(50, 50, 0.5, 0.6))
  expect_lte(two_group_power_exact(50, 50, 0.5, 0.5), 0.10)
  expect_no_error(two_group_power_exact(40, 60, 0.5, 0.6))
})
