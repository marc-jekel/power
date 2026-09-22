#' Bayes factors for observed data
#'
#' Computes, for observed success counts, the Bayes factor of each prediction
#' and the joint Bayes factor across predictions, for three comparisons: the
#' Null `H_0` against the unconstrained baseline model `UBM`, the alternative
#' `H_A` against `UBM`, and `H_A` against `H_0`. The joint Bayes factor is the
#' product of the component Bayes factors.
#'
#' Hypotheses follow the same rule as [power_grid()]: for
#' `alternative = "greater"` the Null is `theta <= theta0` and the alternative
#' is `theta >= theta0 + epsilon`. In the two-group design the quantity is the
#' difference `theta_exp - theta_ctrl` and the boundary is `cutoff`. Group sizes
#' may differ between the control and experimental group and between
#' predictions.
#'
#' Unlike the Shiny app, which shows dashes while inputs are incomplete, this
#' function stops with an error for impossible counts.
#'
#' @inheritParams power_grid
#' @param x Number of successes for each prediction (one-group design).
#' @param n Number of participants, one value or one per prediction
#'   (one-group design).
#' @param x_ctrl,x_exp Successes in the control and experimental group for each
#'   prediction (two-group design).
#' @param n_ctrl,n_exp Group sizes, one value or one per prediction (two-group
#'   design).
#' @param alternative `"greater"` (default) or `"less"`; a single value or one
#'   per prediction.
#'
#' @return A data frame of class `manypred_counts` with one row per prediction
#'   and a final row `"joint"`, holding the counts and the columns `bf_h0`
#'   (`H_0` vs `UBM`), `bf_ha` (`H_A` vs `UBM`) and `bf_ratio` (`H_A` vs `H_0`).
#'
#' @examples
#' analyze_counts(x = c(13, 11, 12), n = 17)
#' analyze_counts(x_ctrl = c(8, 10), n_ctrl = 20, x_exp = c(15, 14), n_exp = 20,
#'                design = "two_group")
#' @export
analyze_counts <- function(x, n,
                           design = c("one_group", "two_group"),
                           x_ctrl, n_ctrl, x_exp, n_exp,
                           theta0 = 0.5, cutoff = 0,
                           alternative = "greater",
                           epsilon = 1e-10, quad_g = NULL) {
  design <- match.arg(design)
  check_scalar(epsilon, "epsilon", lower = 0, upper = 1)

  if (design == "one_group") {
    if (missing(x) || missing(n)) {
      stop("The one-group design needs `x` and `n`.", call. = FALSE)
    }
    K <- length(x)
    n <- recycle(n, K, "n")
    check_counts(x, n, "x", "n")
    ref <- recycle(theta0, K, "theta0")
    if (any(ref <= 0 | ref >= 1)) {
      stop("`theta0` must lie strictly between 0 and 1.", call. = FALSE)
    }
  } else {
    if (missing(x_ctrl) || missing(n_ctrl) || missing(x_exp) || missing(n_exp)) {
      stop("The two-group design needs `x_ctrl`, `n_ctrl`, `x_exp` and `n_exp`.",
           call. = FALSE)
    }
    K <- length(x_ctrl)
    if (length(x_exp) != K) {
      stop("`x_ctrl` and `x_exp` must have the same length.", call. = FALSE)
    }
    n_ctrl <- recycle(n_ctrl, K, "n_ctrl")
    n_exp <- recycle(n_exp, K, "n_exp")
    check_counts(x_ctrl, n_ctrl, "x_ctrl", "n_ctrl")
    check_counts(x_exp, n_exp, "x_exp", "n_exp")
    ref <- recycle(cutoff, K, "cutoff")
    if (any(ref <= -1 | ref >= 1)) {
      stop("`cutoff` must lie strictly between -1 and 1.", call. = FALSE)
    }
  }
  alternative <- recycle(alternative, K, "alternative")
  if (!all(alternative %in% c("greater", "less"))) {
    stop("`alternative` must be \"greater\" or \"less\".", call. = FALSE)
  }

  bf <- matrix(NA_real_, K, 3, dimnames = list(NULL, c("bf_h0", "bf_ha", "bf_ratio")))
  for (i in seq_len(K)) {
    rel <- if (alternative[i] == "greater") .GE else .LE
    h0_rel <- opposite_relation(rel)
    if (design == "one_group") {
      h1_ref <- shift_ref_by_wiggle(ref[i], rel, epsilon)
      bf_h0 <- bf_one_hypothesis(x[i], n[i], ref[i], h0_rel)
      bf_ha <- bf_one_hypothesis(x[i], n[i], h1_ref, rel)
    } else {
      h1_ref <- shift_ref_by_wiggle_two_group(ref[i], rel, epsilon)
      G <- if (is.null(quad_g)) {
        max(4096L, 64L * ceiling(sqrt(max(n_ctrl[i], n_exp[i]))))
      } else {
        as.integer(quad_g)
      }
      bf_h0 <- bf_two_group_single(x_ctrl[i], x_exp[i], n_ctrl[i], n_exp[i],
                                   ref[i], h0_rel, G = G)
      bf_ha <- bf_two_group_single(x_ctrl[i], x_exp[i], n_ctrl[i], n_exp[i],
                                   h1_ref, rel, G = G)
    }
    bf_ratio <- if (is.finite(bf_h0) && bf_h0 > 0 && is.finite(bf_ha) && bf_ha > 0) {
      bf_ha / bf_h0
    } else {
      NA_real_
    }
    bf[i, ] <- c(bf_h0, bf_ha, bf_ratio)
  }

  counts <- if (design == "one_group") {
    data.frame(x = x, n = n)
  } else {
    data.frame(x_ctrl = x_ctrl, n_ctrl = n_ctrl, x_exp = x_exp, n_exp = n_exp)
  }
  body <- data.frame(prediction = as.character(seq_len(K)), counts, bf,
                     stringsAsFactors = FALSE)
  joint <- body[1L, ]
  joint[1L, ] <- NA
  joint$prediction <- "joint"
  joint[, colnames(bf)] <- as.list(apply(bf, 2, prod))

  out <- rbind(body, joint)
  rownames(out) <- NULL
  attr(out, "settings") <- list(design = design, epsilon = epsilon)
  class(out) <- c("manypred_counts", "data.frame")
  out
}

#' @export
print.manypred_counts <- function(x, ...) {
  s <- attr(x, "settings")
  if (!is.null(s)) {
    cat(sprintf("<manypred_counts> %s design, epsilon = %g\n", s$design, s$epsilon))
  }
  print.data.frame(x, ...)
  invisible(x)
}

# Counts must be whole numbers with 0 <= x <= n and n >= 1.
check_counts <- function(x, n, x_name, n_name) {
  if (!is.numeric(x) || !is.numeric(n) || length(x) < 1L || anyNA(x) || anyNA(n) ||
      any(x != round(x)) || any(n != round(n)) || any(n < 1) || any(x < 0) || any(x > n)) {
    stop(sprintf("`%s` must be whole numbers between 0 and `%s`, and `%s` at least 1.",
                 x_name, n_name, n_name), call. = FALSE)
  }
}
