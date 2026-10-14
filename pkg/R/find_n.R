#' Minimum sample size for a target power
#'
#' Finds the smallest sample size per prediction (per group in the two-group
#' design) at which `k` joint predictions reach a target power, both for
#' conventional power (by default all `k` tests significant, see `rule`) and for
#' Bayes factor power, the probability that the joint Bayes factor exceeds
#' `tau`.
#'
#' The search bisects on `n` and then checks that power stays at or above the
#' target for the next 10 sample sizes: binomial power is discrete and can
#' zig-zag, so the first `n` that meets the target may be followed by a dip
#' (Kelter & Pawel, 2025). When that check moves the answer, `adjusted` is
#' `TRUE`. The Bayes factor search is limited to the conventional answer when
#' Bayes factor power reaches the target there, which is almost always the
#' case.
#'
#' @inheritParams power_grid
#' @param target Target power, strictly between 0 and 1. A vector runs the
#'   search once per value.
#' @param k Number of joint predictions. A vector runs the search once per
#'   value.
#' @param compare The competitor in the Bayes factor: `"ubm"` (default) for
#'   `BF(jH_A vs UBM) > tau`, or `"h0"` for `BF(jH_A vs jH_0) > tau`.
#' @param max_n Largest sample size to search. If the target is not reached
#'   there, `n` is `NA`.
#' @param bf If `FALSE`, only the conventional sample size is searched (fast).
#' @param cores Number of cores for the Bayes factor search. Values above 1
#'   fork worker processes and are not supported on Windows, where the search
#'   runs on one core.
#'
#' @return A data frame of class `manypred_n`, one row per `k`, `target` and
#'   method (`"conventional"`, and `"bf_ubm"` or `"bf_h0"`):
#'   * `n`: minimum sample size per prediction (per group);
#'   * `power`: the power achieved at `n`;
#'   * `total_n`: total participants, `n * k` (`n * 2 * k` in the two-group
#'     design);
#'   * `adjusted`: whether the stability check moved `n`;
#'   * `ratio`: conventional `total_n` divided by Bayes factor `total_n`.
#'
#' @examples
#' find_n(target = 0.8, k = 6, bf = FALSE)
#' \donttest{
#' find_n(target = 0.9, k = c(6, 15))
#' }
#' @export
find_n <- function(target = 0.8, k,
                   design = c("one_group", "two_group"),
                   theta = 0.6, theta0 = 0.5,
                   theta_ctrl = 0.5, theta_exp = 0.6, cutoff = 0,
                   alternative = "greater",
                   alpha = 0.05, bonferroni = FALSE, rule = c("all", "any"),
                   tau = 10, epsilon = 1e-10,
                   compare = c("ubm", "h0"),
                   max_n = 5000, bf = TRUE,
                   h = 0.01, w_tol = 1e-12, quad_g = NULL,
                   cores = 1) {
  design <- match.arg(design)
  rule <- match.arg(rule)
  compare <- match.arg(compare)
  check_whole(k, "k")
  check_whole(max_n, "max_n")
  if (length(max_n) != 1L) stop("`max_n` must be a single number.", call. = FALSE)
  if (!is.numeric(target) || length(target) < 1L || anyNA(target) ||
      any(target <= 0 | target >= 1)) {
    stop("`target` must be numbers strictly between 0 and 1.", call. = FALSE)
  }
  check_scalar(alpha, "alpha", lower = 0, upper = 1)
  check_scalar(tau, "tau", lower = 0, upper = Inf)
  check_scalar(epsilon, "epsilon", lower = 0, upper = 1)
  check_scalar(h, "h", lower = 0, upper = Inf)
  if (!is.logical(bonferroni) || length(bonferroni) != 1L || is.na(bonferroni)) {
    stop("`bonferroni` must be TRUE or FALSE.", call. = FALSE)
  }
  cores <- as.integer(cores)
  if (length(cores) != 1L || is.na(cores) || cores < 1L) {
    stop("`cores` must be a whole number >= 1.", call. = FALSE)
  }
  if (cores > 1L && .Platform$OS.type == "windows") {
    message("`cores` > 1 is not supported on Windows; searching on one core.")
    cores <- 1L
  }

  per_group <- if (design == "two_group") 2L else 1L
  method_bf <- paste0("bf_", compare)
  rows <- list()

  for (ki in sort(unique(as.integer(k)))) {
    cols <- make_columns(design, ki, theta, theta0, theta_ctrl, theta_exp,
                         cutoff, alternative, epsilon)

    # Lightweight conventional power: no Bayes factor machinery.
    eval_freq <- function(n) {
      tryCatch(joint_power_cumulative(design, cols, n, alpha, bonferroni, w_tol, rule)[ki],
               error = function(e) NA_real_)
    }

    # Memoised Bayes factor evaluation, cached by n.
    bf_cache <- new.env(hash = TRUE, parent = emptyenv())
    eval_bf_full <- function(n) {
      key <- as.character(n)
      if (exists(key, envir = bf_cache, inherits = FALSE)) {
        return(get(key, envir = bf_cache, inherits = FALSE))
      }
      p <- list(n_cols = ki, n_value = n, log_thr = log(tau), n_draw = 0L,
                conv_h = h, cols = cols, use_bonferroni = bonferroni,
                conv_rule = rule, alpha = alpha, w_tol = w_tol,
                quad_G = if (is.null(quad_g)) "auto" else quad_g)
      result <- tryCatch(
        if (design == "one_group") compute_row_one_group(p) else compute_row_two_group(p),
        error = function(e) NULL)
      assign(key, result, envir = bf_cache, inherits = FALSE)
      result
    }
    bf_eval <- function(n) {
      r <- eval_bf_full(n)
      if (is.null(r)) return(NA_real_)
      s <- r$summaries[[ki]]
      if (compare == "h0") s$prop_above_threshold_ratio else s$prop_above_threshold
    }

    for (tg in sort(unique(target))) {
      freq_res <- nf_stabilize(nf_search(eval_freq, max_n, 1L, tg), eval_freq, max_n, tg)
      n_freq <- freq_res$n
      out <- data.frame(
        k = ki, target = tg, method = "conventional", n = n_freq,
        power = if (is.na(n_freq)) NA_real_ else eval_freq(n_freq),
        total_n = n_freq * ki * per_group, adjusted = freq_res$adjusted,
        stringsAsFactors = FALSE)

      if (isTRUE(bf)) {
        # A Bayes factor answer is (almost always) at or below the conventional
        # one, so search there first; fall back to max_n otherwise.
        bf_upper <- if (!is.na(n_freq) && isTRUE(bf_eval(n_freq) >= tg)) n_freq else max_n
        bf_res <- nf_stabilize(nf_search(bf_eval, bf_upper, cores, tg), bf_eval, bf_upper, tg)
        n_bf <- bf_res$n
        out <- rbind(out, data.frame(
          k = ki, target = tg, method = method_bf, n = n_bf,
          power = if (is.na(n_bf)) NA_real_ else bf_eval(n_bf),
          total_n = n_bf * ki * per_group, adjusted = bf_res$adjusted,
          stringsAsFactors = FALSE))
        out$ratio <- out$total_n[1] / out$total_n[2]
      } else {
        out$ratio <- NA_real_
      }
      rows[[length(rows) + 1L]] <- out
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "settings") <- list(
    design = design, alpha = alpha, bonferroni = bonferroni, tau = tau,
    epsilon = epsilon, compare = compare, max_n = max_n
  )
  class(out) <- c("manypred_n", "data.frame")
  out
}

#' @export
print.manypred_n <- function(x, ...) {
  s <- attr(x, "settings")
  if (!is.null(s)) {
    cat(sprintf("<manypred_n> %s design, alpha = %g%s, tau = %g, epsilon = %g, max n = %d\n",
                s$design, s$alpha, if (s$bonferroni) " (Bonferroni)" else "",
                s$tau, s$epsilon, as.integer(s$max_n)))
  }
  print.data.frame(x, ...)
  invisible(x)
}
