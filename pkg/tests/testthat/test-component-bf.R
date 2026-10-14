# Single-prediction (not joint) Bayes factor summaries returned next to the joint ones.

row_params <- function(cols, n, n_draw = 0L) {
  list(n_cols = length(cols), n_value = n, log_thr = log(10), n_draw = n_draw, conv_h = 0.01,
       cols = cols, use_bonferroni = FALSE, alpha = 0.05, w_tol = 1e-12, quad_G = "auto")
}

test_that("one-group: a prediction's own summary equals a separate one-prediction run", {
  cols <- make_columns("one_group", 4, 0.6, 0.5, 0.5, 0.6, 0, "greater", 1e-10)
  cols[[2]]$p_true <- 0.7
  all4 <- compute_row_one_group(row_params(cols, 15))$summaries
  alone <- compute_row_one_group(row_params(cols[2], 15))$summaries[[1]]
  expect_equal(all4[[2]]$comp_mean_bf_ha, alone$mean_bf_ha)
  expect_equal(all4[[2]]$comp_median_bf_ha, alone$median_bf_ha)
  expect_equal(all4[[2]]$comp_median_bf_ratio, alone$median_bf_ratio)
  # prediction 1: single and joint coincide
  expect_equal(all4[[1]]$comp_mean_bf_ha, all4[[1]]$mean_bf_ha)
  expect_equal(all4[[1]]$comp_median_bf_ha, all4[[1]]$median_bf_ha)
})

test_that("two-group: a prediction's own summary equals a separate one-prediction run", {
  cols <- make_columns("two_group", 3, 0.6, 0.5, 0.5, 0.6, 0, "greater", 1e-10)
  cols[[2]]$p_exp <- 0.7
  all3 <- compute_row_two_group(row_params(cols, 12))$summaries
  alone <- compute_row_two_group(row_params(cols[2], 12))$summaries[[1]]
  expect_equal(all3[[2]]$comp_mean_bf_ha, alone$mean_bf_ha)
  expect_equal(all3[[2]]$comp_median_bf_ha, alone$median_bf_ha)
})
