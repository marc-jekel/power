# ---- bf_distribution ---------------------------------------------------------

test_that("bf_distribution's exact summaries agree with power_grid", {
  d <- bf_distribution(n = 17, k = 30, n_draw = 500, seed = 1)
  g <- power_grid(17, 30)
  expect_s3_class(d, "manypred_dist")
  expect_equal(d$summary$prop_above_ubm, g$bf_power_ubm)
  expect_equal(d$summary$prop_above_h0, g$bf_power_h0)
  expect_equal(10^d$summary$median_log10_ha, g$median_bf_ha)
  expect_equal(10^d$summary$median_log10_h0, g$median_bf_h0)
  expect_equal(10^d$summary$median_log10_ratio, g$median_bf_ratio)
})

test_that("the random draws follow the exact distribution", {
  d <- bf_distribution(n = 17, k = 30, n_draw = 2000, seed = 1)
  expect_gt(length(d$log10_ha), 1900)
  expect_lt(abs(median(d$log10_ha) - d$summary$median_log10_ha), 0.15)
  expect_lt(abs(mean(d$log10_ha > log10(10)) - d$summary$prop_above_ubm), 0.03)
})

test_that("a seed reproduces the draws and leaves the caller's random stream alone", {
  a <- bf_distribution(10, 3, n_draw = 100, seed = 7)
  b <- bf_distribution(10, 3, n_draw = 100, seed = 7)
  expect_equal(a$log10_ha, b$log10_ha)
  set.seed(42); expected <- runif(1)
  set.seed(42); bf_distribution(10, 3, n_draw = 100, seed = 7); after <- runif(1)
  expect_equal(after, expected)
})

test_that("bf_distribution works for the two-group design and validates input", {
  d <- bf_distribution(n = 15, k = 2, design = "two_group", n_draw = 100, seed = 1)
  expect_equal(d$design, "two_group")
  expect_equal(d$summary$prop_above_ubm, power_grid(15, 2, design = "two_group")$bf_power_ubm)
  expect_error(bf_distribution(n = c(5, 10), k = 3), "single number")
  expect_error(bf_distribution(n = 5, k = 3, n_draw = 0), "whole numbers")
  expect_output(print(d), "manypred_dist")
})

test_that("plot.manypred_dist draws all three comparisons from the draws", {
  skip_if_not_installed("ggplot2")
  d <- bf_distribution(n = 17, k = 30, n_draw = 300, seed = 1)
  for (w in c("ha_ubm", "h0_ubm", "ha_h0")) {
    p <- plot(d, which = w)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_equal(plot(d, "ha_ubm")$data$y, d$log10_ha)
  expect_equal(plot(d, "h0_ubm")$data$y, d$log10_h0)
  expect_equal(plot(d, "ha_h0")$data$y, d$log10_ratio)
})

# ---- plot.manypred_grid --------------------------------------------------------

test_that("power curves show both kinds of power for every sample size", {
  skip_if_not_installed("ggplot2")
  g <- power_grid(c(5, 20), 1:6)
  p <- plot(g)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_equal(nrow(p$data), 2 * nrow(g))
  expect_setequal(as.character(p$data$series), c("Bayes factor power", "Conventional power"))
  bf <- p$data[p$data$series == "Bayes factor power", ]
  expect_equal(bf$value, g$bf_power_ubm)
  conv <- p$data[p$data$series == "Conventional power", ]
  expect_equal(conv$value, g$power)
})

test_that("metric selects the Bayes factor comparison, or conventional power only", {
  skip_if_not_installed("ggplot2")
  g <- power_grid(c(5, 20), 1:4)
  expect_equal(plot(g, metric = "bf_power_h0")$data$value[1:nrow(g)], g$bf_power_h0)
  p <- plot(g, metric = "power")
  expect_equal(nrow(p$data), nrow(g))
  expect_equal(unique(as.character(p$data$series)), "Conventional power")
})

test_that("the heatmap shows the chosen metric over n and k", {
  skip_if_not_installed("ggplot2")
  g <- power_grid(c(5, 20), c(2, 4, 8))
  p <- plot(g, type = "heatmap")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_equal(p$data$fill_value, g$bf_power_ubm)
  expect_equal(plot(g, type = "heatmap", metric = "power")$data$fill_value, g$power)
})

test_that("heatmap x-axis labels are thinned so they never overlap", {
  skip_if_not_installed("ggplot2")
  # Few k values: every one is shown, nothing thinned.
  few <- power_grid(c(5, 20), c(2, 4, 8), bf = FALSE)
  breaks_few <- ggplot2::layer_scales(plot(few, type = "heatmap", metric = "power"))$x$get_breaks()
  expect_equal(as.integer(breaks_few), c(2, 4, 8))

  # Many k values (the k = 1:50 case that used to overlap): capped at 15.
  many <- power_grid(5, 1:50, bf = FALSE)
  breaks_many <- ggplot2::layer_scales(plot(many, type = "heatmap", metric = "power"))$x$get_breaks()
  expect_lte(length(breaks_many), 15)
  expect_true(1 %in% as.integer(breaks_many))
  expect_true(50 %in% as.integer(breaks_many))
})

test_that("thin_breaks keeps everything under the cap and always the ends", {
  expect_equal(thin_breaks(1:10, 15), 1:10)
  out <- thin_breaks(1:50, 15)
  expect_lte(length(out), 15)
  expect_equal(out[1], 1)
  expect_equal(out[length(out)], 50)
  expect_equal(out, sort(unique(out)))
})

test_that("plotting needs a Bayes factor grid for Bayes factor metrics", {
  skip_if_not_installed("ggplot2")
  g <- power_grid(c(5, 20), 1:3, bf = FALSE)
  expect_error(plot(g), "bf = TRUE")
  expect_no_error(plot(g, metric = "power"))
  expect_error(plot.manypred_grid(data.frame(a = 1)), "power_grid")
})

# ---- latex_table -------------------------------------------------------------

test_that("latex_table builds a booktabs table with the app's cell formats", {
  g <- power_grid(c(5, 20), c(1, 6, 15))
  tex <- latex_table(g, label = "tab:x", caption = "My caption")
  expect_s3_class(tex, "manypred_latex")
  lines <- strsplit(unclass(tex), "\n")[[1]]
  expect_equal(lines[1], "\\begin{table}[ht]")
  expect_equal(lines[length(lines)], "\\end{table}")
  expect_true("\\caption{My caption}" %in% lines)
  expect_true("\\label{tab:x}" %in% lines)
  expect_true("\\begin{tabular}{cccccccccc}" %in% lines)
  expect_true(all(c("\\toprule", "\\midrule", "\\bottomrule") %in% lines))
  expect_true(any(grepl("\\multicolumn{3}{c}{6 predictions}", lines, fixed = TRUE)))
  expect_true(any(grepl("\\cmidrule(lr){5-7}", lines, fixed = TRUE)))
  # data rows: N & (BF power, conv. power, median BF) x 3 groups
  row5 <- lines[grepl("^5 & ", lines)]
  cells <- strsplit(sub(" \\\\\\\\$", "", row5), " & ")[[1]]
  expect_length(cells, 1 + 3 * 3)
  b <- g[g$n == 5 & g$k == 6, ]
  expect_equal(cells[5], paste0(round(b$bf_power_ubm * 100, 1), "\\%"))
  expect_equal(cells[7], latex_bf(b$median_bf_ha))
})

test_that("k and columns choose what is shown", {
  g <- power_grid(20, c(1, 6, 15, 30))
  auto <- latex_table(g)                       # 1, about half, all
  expect_match(auto, "1 prediction", fixed = TRUE)
  expect_match(auto, "15 predictions", fixed = TRUE)
  expect_match(auto, "30 predictions", fixed = TRUE)
  expect_false(grepl("6 predictions", auto, fixed = TRUE))
  pick <- latex_table(g, k = c(6, 30), columns = c("bf_power", "median_bf"))
  expect_match(pick, "\\begin{tabular}{ccccc}", fixed = TRUE)
  expect_false(grepl("Conv.", pick, fixed = TRUE))
  expect_error(latex_table(g, k = 7), "present in")
})

test_that("a grid without Bayes factors can still be tabulated as conventional power", {
  g <- power_grid(c(20, 100), c(1, 15), bf = FALSE)
  expect_error(latex_table(g), "bf = TRUE")
  tex <- latex_table(g, columns = "power")
  expect_match(tex, "Conv.\\ power", fixed = TRUE)
  expect_false(grepl("Median BF", tex, fixed = TRUE))
})

test_that("the note reports the settings used", {
  g <- power_grid(20, c(1, 6), bonferroni = TRUE, tau = 100, alpha = 0.01)
  tex <- latex_table(g)
  expect_match(tex, "> 100$", fixed = TRUE)
  expect_match(tex, "\\alpha = 0.01", fixed = TRUE)
  expect_match(tex, "Bonferroni-corrected", fixed = TRUE)
})

test_that("standalone wraps the table in a document, and printing shows plain LaTeX", {
  g <- power_grid(20, c(1, 6))
  doc <- latex_table(g, standalone = TRUE)
  expect_match(doc, "^\\\\documentclass")
  expect_match(doc, "\\begin{document}", fixed = TRUE)
  expect_match(doc, "\\usepackage{booktabs}", fixed = TRUE)
  expect_output(print(doc), "\\begin{table}", fixed = TRUE)
  expect_error(latex_table(data.frame(n = 1)), "power_grid")
})

test_that("cell formatters handle missing and extreme values like the app", {
  expect_equal(latex_pct(NA), "---")
  expect_equal(latex_pct(0.1011), "10.1\\%")
  expect_equal(latex_bf(0), "---")
  expect_equal(latex_bf(Inf), "---")
  expect_equal(latex_bf(2.34), "2.3")
  expect_equal(latex_bf(8300), "$8.3 \\times 10^{3}$")
  expect_equal(latex_bf(1.8e27), "$1.8 \\times 10^{27}$")
})
