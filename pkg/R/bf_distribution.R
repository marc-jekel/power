#' Distribution of the joint Bayes factor at one sample size
#'
#' For one sample size `n` and `k` joint predictions, returns the sampling
#' distribution of the Bayes factor for `jH_0` vs `UBM`, `jH_A` vs `UBM` and
#' `jH_A` vs `jH_0`, as displayed in the app's box/violin plots. The
#' distribution is exact (see [power_grid()]); the draws used for the plot are a
#' random sample from it, while the reported medians and the probability of
#' exceeding `tau` are exact.
#'
#' @inheritParams power_grid
#' @param n Sample size per prediction (per group in the two-group design). A
#'   single whole number.
#' @param k Number of joint predictions. A single whole number.
#' @param n_draw Number of random draws kept for plotting.
#' @param seed Optional seed, applied locally: the random number generator is
#'   restored afterwards.
#'
#' @return An object of class `manypred_dist`: a list with the draws
#'   `log10_h0`, `log10_ha` and `log10_ratio` (log10 Bayes factors), `summary`
#'   (exact medians on the log10 scale, and `prop_above_ubm`, `prop_above_h0`),
#'   and the settings. Use [plot()][plot.manypred_dist] to draw it.
#'
#' @examples
#' d <- bf_distribution(n = 17, k = 30, n_draw = 500)
#' d
#' @export
bf_distribution <- function(n, k,
                            design = c("one_group", "two_group"),
                            theta = 0.6, theta0 = 0.5,
                            theta_ctrl = 0.5, theta_exp = 0.6, cutoff = 0,
                            alternative = "greater",
                            tau = 10, epsilon = 1e-10,
                            n_draw = 2000L, seed = NULL,
                            h = 0.01, w_tol = 1e-12, quad_g = NULL) {
  design <- match.arg(design)
  for (v in list(list(n, "n"), list(k, "k"))) {
    check_whole(v[[1]], v[[2]])
    if (length(v[[1]]) != 1L) stop(sprintf("`%s` must be a single number.", v[[2]]), call. = FALSE)
  }
  check_whole(n_draw, "n_draw")
  check_scalar(tau, "tau", lower = 0, upper = Inf)
  check_scalar(epsilon, "epsilon", lower = 0, upper = 1)
  check_scalar(h, "h", lower = 0, upper = Inf)
  cols <- make_columns(design, k, theta, theta0, theta_ctrl, theta_exp,
                       cutoff, alternative, epsilon)

  if (!is.null(seed)) {
    # Draw reproducibly without disturbing the caller's random number stream.
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
            else rm(".Random.seed", envir = globalenv()), add = TRUE)
    set.seed(seed)
  }

  p <- list(n_cols = k, n_value = as.integer(n), log_thr = log(tau),
            n_draw = as.integer(n_draw), conv_h = h, cols = cols,
            use_bonferroni = FALSE, alpha = 0.05, w_tol = w_tol,
            quad_G = if (is.null(quad_g)) "auto" else quad_g)
  res <- if (design == "one_group") compute_row_one_group(p) else compute_row_two_group(p)
  s <- res$summaries[[k]]
  to_log10 <- function(v) { v <- v[is.finite(v)]; v / log(10) }

  out <- list(
    log10_h0 = to_log10(res$log_bf_h0_cum[, k]),
    log10_ha = to_log10(res$log_bf_ha_cum[, k]),
    log10_ratio = to_log10(res$log_bf_ratio_cum[, k]),
    summary = list(
      median_log10_h0 = s$median_log10_h0,
      median_log10_ha = s$median_log10_ha,
      median_log10_ratio = s$median_log10_ratio,
      prop_above_ubm = s$prop_above_threshold,
      prop_above_h0 = s$prop_above_threshold_ratio
    ),
    n = as.integer(n), k = as.integer(k), tau = tau, design = design
  )
  class(out) <- "manypred_dist"
  out
}

#' @export
print.manypred_dist <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<manypred_dist> %s design, n = %d per prediction, k = %d, tau = %g\n",
              x$design, x$n, x$k, x$tau))
  cat(sprintf("  median BF(jH0 vs UBM)  = %.3g\n", 10^s$median_log10_h0))
  cat(sprintf("  median BF(jHA vs UBM)  = %.3g   P(BF > tau) = %.3f\n",
              10^s$median_log10_ha, s$prop_above_ubm))
  cat(sprintf("  median BF(jHA vs jH0)  = %.3g   P(BF > tau) = %.3f\n",
              10^s$median_log10_ratio, s$prop_above_h0))
  invisible(x)
}

#' Plot the distribution of the Bayes factor
#'
#' A violin plot with an inner box plot of the log10 Bayes factor, with the
#' evidence threshold `tau` and its reciprocal marked, as in the app. The
#' median label and the percentage above `tau` are exact.
#'
#' @param x A `manypred_dist` object from [bf_distribution()].
#' @param which Which comparison: `"ha_ubm"` (default), `"h0_ubm"` or
#'   `"ha_h0"`.
#' @param ... Not used.
#' @return A `ggplot` object. Needs the ggplot2 package.
#' @examples
#' \donttest{
#' plot(bf_distribution(n = 17, k = 30, n_draw = 500))
#' }
#' @export
plot.manypred_dist <- function(x, which = c("ha_ubm", "h0_ubm", "ha_h0"), ...) {
  need_ggplot2()
  which <- match.arg(which)
  j <- if (x$k > 1) "j" else ""
  s <- x$summary
  log_thr <- log10(x$tau)
  switch(which,
    h0_ubm = make_gg_violin(x$log10_h0, paste0("BF(", j, "H0 vs UBM)"),
                            "#cbd5e1", "#475569", log_thr,
                            exact_pct_above = NULL,
                            exact_median_log10 = s$median_log10_h0),
    ha_h0 = make_gg_violin(x$log10_ratio, paste0("BF(", j, "HA vs ", j, "H0)"),
                           "#fef3c7", "#b45309", log_thr,
                           exact_pct_above = s$prop_above_h0,
                           exact_median_log10 = s$median_log10_ratio),
    ha_ubm = make_gg_violin(x$log10_ha, paste0("BF(", j, "HA vs UBM)"),
                            "#ccfbf1", "#0f766e", log_thr,
                            exact_pct_above = s$prop_above_ubm,
                            exact_median_log10 = s$median_log10_ha))
}

need_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Plotting needs the ggplot2 package: install.packages(\"ggplot2\").", call. = FALSE)
  }
  if (!requireNamespace("ggtext", quietly = TRUE)) {
    stop("Plotting needs the ggtext package: install.packages(\"ggtext\").", call. = FALSE)
  }
}
