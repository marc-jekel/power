# Table 5 (tab:BFplay): Bayes factor power, P(BF(jH_A vs UBM) > 10), and
# Table 4 (tab:BFmedianplay): median Bayes factors. theta_A = 0.6 throughout.

test_that("BF power matches the paper (tau = 10, bin size h = 0.01)", {
  paper <- data.frame(
    n = c(5, 5, 5, 10, 10, 10, 20, 20, 20, 100),
    k = c(6, 15, 30, 6, 15, 30, 6, 15, 30, 6),
    power = c(.10, .32, .47, .19, .56, .78, .39, .85, .98, .97)
  )
  for (i in seq_len(nrow(paper))) {
    expect_equal(round(bf_power(paper$n[i], paper$k[i]), 2), paper$power[i],
                 info = sprintf("N = %d, k = %d", paper$n[i], paper$k[i]))
  }
})

test_that("BF power is essentially 1 where the paper reports ~1", {
  expect_gt(bf_power(100, 15), 0.995)
  expect_gt(bf_power(100, 30), 0.995)
})

test_that("median BFs shown as numbers match the paper (h = 0.002)", {
  skip_on_cran()
  # `sf` is the number of significant digits the paper shows for that cell.
  cells <- data.frame(
    n     = c(5,   10,      5,    5,    5,    10,   10,   10,  20,   20,  20,   100,  100,  5,  10),
    k     = c(6,   6,       6,    15,   30,   6,    15,   30,  6,    15,  30,   6,    15,   6,  6),
    what  = c("h0", "h0",   "ha", "ha", "ha", "ha", "ha", "ha", "ha", "ha", "ha", "ha", "ha", "ratio", "ratio"),
    paper = c(0.020, 0.00466, 1.91, 3.09, 7.34, 3.43, 14.8, 165, 7.42, 103, 8300, 41.3, 9120, 66, 612),
    sf    = c(2,    3,      3,    3,    3,    3,    3,    3,   3,    3,   2,    3,    3,    2,  3),
    stringsAsFactors = FALSE
  )
  for (i in seq_len(nrow(cells))) {
    m <- median_bf(cells$n[i], cells$k[i])
    expect_equal(signif(m[[cells$what[i]]], cells$sf[i]), cells$paper[i],
                 info = sprintf("N = %d, k = %d, %s", cells$n[i], cells$k[i], cells$what[i]))
  }
})

test_that("median BFs shown as bounds match the paper at their tightest (h = 0.002)", {
  skip_on_cran()
  # jH0 vs UBM, "< 10^-n":  c(N, k, n)
  lt <- list(c(5, 15, 4), c(5, 30, 8), c(10, 15, 6), c(10, 30, 12), c(20, 6, 3),
             c(20, 15, 8), c(20, 30, 17), c(100, 6, 8), c(100, 15, 22), c(100, 30, 45))
  for (x in lt) expect_below_tightest(median_bf(x[1], x[2])[["h0"]], x[3])

  # jH_A vs jH0, "> 10^n":  c(N, k, n)
  gt <- list(c(5, 15, 4), c(5, 30, 9), c(10, 15, 7), c(10, 30, 14), c(20, 6, 4),
             c(20, 15, 10), c(20, 30, 21), c(100, 6, 10), c(100, 15, 26), c(100, 30, 53))
  for (x in gt) expect_above_tightest(median_bf(x[1], x[2])[["ratio"]], x[3])

  # jH_A vs UBM at N = 100, k = 30
  expect_above_tightest(median_bf(100, 30)[["ha"]], 7)
})
