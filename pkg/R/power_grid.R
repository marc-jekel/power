#' Power and Bayes factor power for joint predictions
#'
#' Computes, for every combination of sample size `n` and number of joint
#' predictions `k`, the conventional power to reject all `k` Null hypotheses and
#' (optionally) the exact distribution summaries of the Bayes factors for the
#' joint hypotheses `jH_A` (all alternatives hold), `jH_0` (all Nulls hold) and
#' the unconstrained baseline model `UBM`.
#'
#' Each prediction is one-sided. In the `"one_group"` design a prediction is
#' about a single proportion `theta` (Null `theta <= theta0`, alternative
#' `theta > theta0`, for `alternative = "greater"`). In the `"two_group"` design
#' it compares a treatment proportion with a control proportion (Null
#' `theta_exp - theta_ctrl <= cutoff`). The strict alternative is implemented as
#' `theta >= theta0 + epsilon` (or `theta <= theta0 - epsilon` for
#' `alternative = "less"`), because order-constrained inference needs weak
#' inequalities.
#'
#' Bayes factors are computed exactly over all binomial outcomes; the joint
#' distribution over predictions is obtained by FFT convolution of the
#' per-prediction log Bayes factor distributions on a grid of width `h`.
#' Predictions are cumulative: the row for `k` uses predictions `1..k`, so
#' per-prediction settings (vectors) are read in order.
#'
#' @param n Sample size(s) per prediction (per group in the two-group design).
#'   A vector of whole numbers.
#' @param k Number(s) of joint predictions to report. A vector of whole numbers.
#' @param design `"one_group"` (default) or `"two_group"`.
#' @param theta True proportion (one-group). A single value, or one value per
#'   prediction (length `max(k)`).
#' @param theta0 Boundary between Null and alternative (one-group). Recycled
#'   like `theta`.
#' @param theta_ctrl,theta_exp True control and experimental proportions
#'   (two-group). Recycled like `theta`.
#' @param cutoff Boundary for the difference `theta_exp - theta_ctrl`
#'   (two-group). Recycled like `theta`.
#' @param alternative `"greater"` (default) or `"less"`; a single value or one
#'   per prediction.
#' @param alpha Type I error rate for the conventional power.
#' @param bonferroni If `TRUE`, each of the `k` tests uses `alpha / k`. Default
#'   `FALSE`.
#' @param rule The decision rule of the conventional test: `"all"` (default),
#'   all `k` tests significant (a conjunction, an intersection-union test; no
#'   alpha correction is needed), or `"any"`, at least one test significant (a
#'   disjunction; the familywise error rate then grows with `k`, so
#'   `bonferroni = TRUE` is usually wanted). Only the conventional power
#'   changes, the Bayes factor columns always refer to all predictions
#'   holding jointly. Tests are assumed independent.
#' @param tau Evidence threshold for the Bayes factor power.
#' @param epsilon Minimum separation between the Null and the alternative
#'   boundary. Default `1e-10`, the value used in the manuscript.
#' @param bf If `TRUE` (default), also compute the exact Bayes factor summaries.
#'   The conventional power is always computed; with `bf = FALSE` the call is
#'   fast even for large `n`, whereas the Bayes factor part can be slow for
#'   large `n` in the two-group design.
#' @param h Bin width for the convolution of log Bayes factors. Smaller is
#'   finer and slower. Medians of the Bayes factor are sensitive to it (the
#'   manuscript's table of median Bayes factors uses `h = 0.002`); Bayes factor
#'   power changes by less than about 0.01 in the manuscript's tables.
#' @param w_tol Outcomes with probability below `w_tol` times the maximum are
#'   dropped (two-group design).
#' @param quad_g Quadrature grid size for the two-group Bayes factor; `NULL`
#'   (default) chooses it from `n`.
#'
#' @return A data frame of class `manypred_grid` with one row per `n` and `k`:
#'   * `n`, `k`;
#'   * `power`: conventional joint power;
#'   * `bf_power_ubm`, `bf_power_h0`: probability that `BF(jH_A vs UBM)` and
#'     `BF(jH_A vs jH_0)` exceed `tau`;
#'   * `median_bf_h0`, `median_bf_ha`, `median_bf_ratio`: median Bayes factors
#'     for `jH_0 vs UBM`, `jH_A vs UBM` and `jH_A vs jH_0`;
#'   * `mean_bf_h0`, `mean_bf_ha`, `mean_bf_ratio`: the corresponding means.
#'
#'   The Bayes factor columns are absent when `bf = FALSE`.
#'
#' @examples
#' power_grid(n = c(20, 100), k = c(1, 15, 30), bf = FALSE)
#' power_grid(n = c(5, 10), k = c(2, 4))
#' @export
power_grid <- function(n, k,
                       design = c("one_group", "two_group"),
                       theta = 0.6, theta0 = 0.5,
                       theta_ctrl = 0.5, theta_exp = 0.6, cutoff = 0,
                       alternative = "greater",
                       alpha = 0.05, bonferroni = FALSE, rule = c("all", "any"),
                       tau = 10, epsilon = 1e-10,
                       bf = TRUE,
                       h = 0.01, w_tol = 1e-12, quad_g = NULL) {
  design <- match.arg(design)
  rule <- match.arg(rule)
  check_whole(n, "n")
  check_whole(k, "k")
  check_scalar(alpha, "alpha", lower = 0, upper = 1)
  check_scalar(tau, "tau", lower = 0, upper = Inf)
  check_scalar(epsilon, "epsilon", lower = 0, upper = 1)
  check_scalar(h, "h", lower = 0, upper = Inf)
  if (!is.logical(bonferroni) || length(bonferroni) != 1L || is.na(bonferroni)) {
    stop("`bonferroni` must be TRUE or FALSE.", call. = FALSE)
  }

  n <- unique(as.integer(n))
  k <- sort(unique(as.integer(k)))
  cols <- make_columns(design, max(k), theta, theta0, theta_ctrl, theta_exp,
                       cutoff, alternative, epsilon)

  rows <- lapply(n, function(ni) {
    out <- data.frame(n = ni, k = k)
    out$power <- joint_power_cumulative(design, cols, ni, alpha, bonferroni, w_tol, rule)[k]
    if (isTRUE(bf)) {
      p <- list(n_cols = max(k), n_value = ni, log_thr = log(tau), n_draw = 0L,
                conv_h = h, cols = cols, use_bonferroni = bonferroni,
                conv_rule = rule, alpha = alpha, w_tol = w_tol,
                quad_G = if (is.null(quad_g)) "auto" else quad_g)
      res <- if (design == "one_group") compute_row_one_group(p) else compute_row_two_group(p)
      pick <- function(field) {
        vapply(res$summaries[k], function(s) s[[field]], numeric(1))
      }
      out$bf_power_ubm    <- pick("prop_above_threshold")
      out$bf_power_h0     <- pick("prop_above_threshold_ratio")
      out$median_bf_h0    <- pick("median_bf_h0")
      out$median_bf_ha    <- pick("median_bf_ha")
      out$median_bf_ratio <- pick("median_bf_ratio")
      out$mean_bf_h0      <- pick("mean_bf_h0")
      out$mean_bf_ha      <- pick("mean_bf_ha")
      out$mean_bf_ratio   <- pick("mean_bf_ratio")
    }
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "settings") <- list(
    design = design, alternative = alternative, alpha = alpha,
    bonferroni = bonferroni, rule = rule, tau = tau, epsilon = epsilon, h = h
  )
  class(out) <- c("manypred_grid", "data.frame")
  out
}

#' @export
print.manypred_grid <- function(x, ...) {
  s <- attr(x, "settings")
  # Subsetting (x[, cols]) drops the attribute; print the bare table then.
  if (!is.null(s)) {
    cat(sprintf("<manypred_grid> %s design, alpha = %g%s%s, tau = %g, epsilon = %g\n",
                s$design, s$alpha, if (s$bonferroni) " (Bonferroni)" else "",
                if (identical(s$rule, "any")) ", at least one test significant" else "",
                s$tau, s$epsilon))
  }
  print.data.frame(x, ...)
  invisible(x)
}

# ---- internal helpers --------------------------------------------------------

# Boundary rule of the apps (get_effective_hypotheses): the Null sits at the
# reference value, the alternative is moved away from it by epsilon.
make_columns <- function(design, K, theta, theta0, theta_ctrl, theta_exp,
                         cutoff, alternative, epsilon) {
  alternative <- recycle(alternative, K, "alternative")
  if (!all(alternative %in% c("greater", "less"))) {
    stop("`alternative` must be \"greater\" or \"less\".", call. = FALSE)
  }
  greater <- alternative == "greater"
  ref <- recycle(if (design == "one_group") theta0 else cutoff, K,
                 if (design == "one_group") "theta0" else "cutoff")
  h1_ref <- ref + ifelse(greater, epsilon, -epsilon)
  h1_relation <- rep(.GE, K); h1_relation[!greater] <- .LE
  h0_relation <- rep(.LE, K); h0_relation[!greater] <- .GE

  if (design == "one_group") {
    theta <- recycle(theta, K, "theta")
    if (any(theta < 0 | theta > 1)) stop("`theta` must lie in [0, 1].", call. = FALSE)
    if (any(h1_ref <= 0 | h1_ref >= 1)) {
      stop("`theta0` +/- `epsilon` must lie strictly between 0 and 1.", call. = FALSE)
    }
    lapply(seq_len(K), function(i) list(
      p_true = theta[i], h0_ref = ref[i], h0_relation = h0_relation[i],
      h1_ref = h1_ref[i], h1_relation = h1_relation[i]))
  } else {
    theta_ctrl <- recycle(theta_ctrl, K, "theta_ctrl")
    theta_exp <- recycle(theta_exp, K, "theta_exp")
    if (any(theta_ctrl < 0 | theta_ctrl > 1 | theta_exp < 0 | theta_exp > 1)) {
      stop("`theta_ctrl` and `theta_exp` must lie in [0, 1].", call. = FALSE)
    }
    if (any(abs(h1_ref) >= 1)) {
      stop("`cutoff` +/- `epsilon` must lie strictly between -1 and 1.", call. = FALSE)
    }
    lapply(seq_len(K), function(i) list(
      p_ctrl = theta_ctrl[i], p_exp = theta_exp[i],
      h0_ref = ref[i], h0_relation = h0_relation[i],
      h1_ref = h1_ref[i], h1_relation = h1_relation[i]))
  }
}

# Conventional joint power for predictions 1..K (cumulative), the single place
# where the Bonferroni rule lives: with k tests, every test uses alpha / k.
# Identical calls are computed once.
joint_power_cumulative <- function(design, cols, n, alpha, bonferroni, w_tol, rule = "all") {
  memo <- new.env(parent = emptyenv())
  one <- function(col, alpha_eff) {
    alt <- if (identical(col$h1_relation, .GE)) "greater" else "less"
    # Key from numbers and the direction only: pasting the relation symbols
    # would need a translation to the native encoding (warns in the C locale).
    nums <- unlist(col[setdiff(names(col), c("h0_relation", "h1_relation"))])
    key <- paste(c(nums, alpha_eff, alt), collapse = "|")
    if (!is.null(hit <- memo[[key]])) return(hit)
    val <- if (design == "one_group") {
      exact_binom_power(n = n, p_true = col$p_true, p0 = col$h0_ref,
                        alpha = alpha_eff, alternative = alt)
    } else {
      two_group_power_exact(n_ctrl = n, n_exp = n,
                            p_ctrl = col$p_ctrl, p_exp = col$p_exp,
                            alpha = alpha_eff, alternative = alt,
                            delta = col$h0_ref %||% 0, w_tol = w_tol)
    }
    memo[[key]] <- val
    val
  }
  vapply(seq_along(cols), function(c_end) {
    alpha_eff <- if (bonferroni) alpha / c_end else alpha
    combine_powers(vapply(seq_len(c_end), function(i) one(cols[[i]], alpha_eff), numeric(1)), rule)
  }, numeric(1))
}

recycle <- function(x, K, name) {
  if (length(x) == K) return(x)
  if (length(x) == 1L) return(rep(x, K))
  stop(sprintf("`%s` must have length 1 or one value per prediction (%d).", name, K),
       call. = FALSE)
}

check_whole <- function(x, name) {
  if (!is.numeric(x) || length(x) < 1L || anyNA(x) || any(x != round(x)) || any(x < 1)) {
    stop(sprintf("`%s` must be a vector of whole numbers >= 1.", name), call. = FALSE)
  }
}

check_scalar <- function(x, name, lower, upper) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= lower || x >= upper) {
    stop(sprintf("`%s` must be a single number strictly between %s and %s.",
                 name, lower, upper), call. = FALSE)
  }
}
