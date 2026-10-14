# Decision rule of the conventional test: all tests significant (conjunction)
# versus at least one test significant (disjunction).

test_that("rule = 'any' is 1 - prod(1 - power) of the single tests (one group)", {
  p1 <- exact_binom_power(n = 20, p_true = 0.6, p0 = 0.5, alpha = 0.05, alternative = "greater")
  g <- power_grid(n = 20, k = 1:5, rule = "any", bf = FALSE)
  expect_equal(g$power, 1 - (1 - p1)^(1:5))
  # default is the conjunction
  expect_equal(power_grid(n = 20, k = 1:5, bf = FALSE)$power, p1^(1:5))
  expect_equal(power_grid(n = 20, k = 1:5, rule = "all", bf = FALSE)$power, p1^(1:5))
})

test_that("with Bonferroni every test uses alpha / k, also for the disjunction", {
  p3 <- exact_binom_power(n = 20, p_true = 0.6, p0 = 0.5, alpha = 0.05 / 3, alternative = "greater")
  g <- power_grid(n = 20, k = 3, rule = "any", bonferroni = TRUE, bf = FALSE)
  expect_equal(g$power, 1 - (1 - p3)^3)
  expect_equal(round(g$power, 4), 0.1452)
})

test_that("the disjunction is never less powerful than the conjunction", {
  a <- power_grid(n = c(10, 50), k = c(2, 6), rule = "any", bf = FALSE)
  b <- power_grid(n = c(10, 50), k = c(2, 6), rule = "all", bf = FALSE)
  expect_true(all(a$power >= b$power))
})

test_that("two-group disjunction power is 1 - prod(1 - power)", {
  p1 <- two_group_power_exact(n_ctrl = 30, n_exp = 30, p_ctrl = 0.5, p_exp = 0.6,
                              alpha = 0.05, alternative = "greater", delta = 0, w_tol = 1e-12)
  g <- power_grid(n = 30, k = 2, design = "two_group", rule = "any", bf = FALSE)
  expect_equal(g$power, 1 - (1 - p1)^2)
})

test_that("find_n searches the disjunction power (k = 3, Bonferroni: N = 103 at 80%)", {
  g <- find_n(target = 0.8, k = 3, rule = "any", bonferroni = TRUE, bf = FALSE)
  expect_equal(g$n, 103)
  expect_equal(round(g$power, 4), 0.8306)
})

test_that("the Bayes factor columns do not depend on the rule", {
  a <- power_grid(n = 10, k = 3, rule = "any")
  b <- power_grid(n = 10, k = 3, rule = "all")
  expect_equal(a$bf_power_ubm, b$bf_power_ubm)
})

test_that("an unknown rule is rejected", {
  expect_error(power_grid(n = 10, k = 2, rule = "some"), "should be one of")
})
