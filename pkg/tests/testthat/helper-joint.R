# Relation symbols built with intToUtf8() so they are UTF-8-marked in any locale
# (a literal "\u2264" typed at top level is not, when R runs in the C locale).
LE <- intToUtf8(0x2264)
GE <- intToUtf8(0x2265)

# Joint distributions of log BFs for k identical one-group predictions
# (H0: theta <= 0.5, HA: theta >= 0.5, true theta = 0.6), built only from the
# package's own functions. Same construction the Shiny app uses per row.
joint_dists <- function(n, k, p_true = 0.6, h = 0.01) {
  at <- single_pred_bf_atoms(n, p_true, 0.5, LE, 0.5, GE)
  conv <- function(v) {
    ok <- is.finite(v)
    bf_conv_cumulative(rep(list(v[ok]), k), rep(list(at$w[ok]), k), h = h)[[k]]
  }
  list(h0 = conv(at$log_h0), ha = conv(at$log_ha), ratio = conv(at$log_ratio))
}

bf_power <- function(n, k, tau = 10, ...) {
  conv_prop_above(joint_dists(n, k, ...)$ha, log(tau))
}

median_bf <- function(n, k, h = 0.002) {
  d <- joint_dists(n, k, h = h)
  vapply(d, function(x) exp(conv_weighted_median(x)), numeric(1))
}

# The tightest valid "< 10^-n" is the n with 10^-(n+1) <= x < 10^-n; likewise
# the tightest "> 10^n" has 10^n < x <= 10^(n+1).
expect_below_tightest <- function(x, n) {
  testthat::expect_lt(x, 10^-n)
  testthat::expect_gte(x, 10^-(n + 1))
}
expect_above_tightest <- function(x, n) {
  testthat::expect_gt(x, 10^n)
  testthat::expect_lte(x, 10^(n + 1))
}

# One-group frequentist joint power, with or without Bonferroni (alpha / k).
joint_power <- function(n, k, bonferroni = FALSE, p_true = 0.6, alpha = 0.05) {
  exact_binom_power(n, p_true, alpha = if (bonferroni) alpha / k else alpha)^k
}

# ---- two-group (treatment vs control) ---------------------------------------

# Conventional joint power, theta_c = 0.5, theta_t = 0.6, equal group sizes.
joint_power_2g <- function(n, k, bonferroni = FALSE, alpha = 0.05) {
  two_group_power_exact(n, n, 0.5, 0.6, alpha = if (bonferroni) alpha / k else alpha)^k
}

# BF power P(BF(jH_A vs UBM) > tau) for k identical treatment-vs-control
# predictions with H0: theta_t - theta_c <= 0 and HA: theta_t - theta_c >= 0.
bf_power_2g <- function(n, k, tau = 10) {
  at <- single_pred_2grp_atoms(n, 0.5, 0.6, 0, LE, 0, GE)
  ok <- is.finite(at$log_ha)
  d <- bf_conv_cumulative(rep(list(at$log_ha[ok]), k), rep(list(at$w[ok]), k))[[k]]
  conv_prop_above(d, log(tau))
}
