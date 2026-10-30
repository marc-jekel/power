# plot.manypred_counts(): accumulation of evidence across predictions

test_that("plot.manypred_counts draws one bar and one running-product point per prediction", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggtext")
  g <- analyze_counts(x = c(13, 11, 12, 6, 14), n = 17)
  p <- plot(g)
  expect_s3_class(p, "ggplot")
  bars <- Filter(function(l) inherits(l$geom, "GeomCol"), p$layers)[[1]]$data
  pts <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)[[1]]$data
  expect_equal(nrow(bars), 5L)
  expect_equal(nrow(pts), 5L)
  # the last running product is the joint Bayes factor of the table
  joint <- g$bf_ha[g$prediction == "joint"]
  expect_equal(10^pts$value[5], joint, tolerance = 1e-8)
  # the running product is the cumulative product of the single Bayes factors
  expect_equal(10^pts$value, cumprod(g$bf_ha[1:5]), tolerance = 1e-8)
})

test_that("plot.manypred_counts works for one prediction, other comparisons and two groups", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggtext")
  expect_s3_class(plot(analyze_counts(13, 17)), "ggplot")
  g2 <- analyze_counts(x_ctrl = c(8, 10), n_ctrl = 20, x_exp = c(15, 14), n_exp = 20,
                       design = "two_group")
  expect_s3_class(plot(g2, which = "ha_h0"), "ggplot")
  expect_s3_class(plot(g2, which = "h0_ubm", tau = 3), "ggplot")
})

test_that("plot.manypred_counts rejects other objects", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggtext")
  expect_error(plot.manypred_counts(data.frame(a = 1)), "analyze_counts")
})
