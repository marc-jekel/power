# One-group design: each prediction is a one-sided hypothesis about a single
# binomial proportion. Lifted verbatim from app_one_binom.r.

# Prior probability of H_a under Uniform(0,1) prior on theta.
# H_a: theta {rel} h1_ref.
ha_prior_vol_one_group <- function(h1_ref, rel) {
  if (is.na(h1_ref)) return(NA_real_)
  if (identical(rel, "\u2265")) 1 - h1_ref
  else                      h1_ref
}

exact_binom_power <- function(n = 5, p_true = .6, p0 = 0.5, alpha = 0.05,
                              alternative = "greater") {
  x <- 0:n
  pvals <- if (alternative == "greater") {
    pbinom(x - 1L, n, p0, lower.tail = FALSE)
  } else {
    pbinom(x, n, p0, lower.tail = TRUE)
  }
  sum(dbinom(x[pvals <= alpha], n, p_true))
}

bf_binom_analytic_one <- function(k, n, c = 0.5, dir = "leq") {
  if (dir == "leq") {
    return(pbeta(c, k + 1, n - k + 1) / c)
  }
  if (dir == "geq") {
    return((1 - pbeta(c, k + 1, n - k + 1)) / (1 - c))
  }
  stop("dir must be 'leq' or 'geq'")
}

relation_to_dir <- function(rel) {
  if (identical(rel, "\u2264")) return("leq")
  if (identical(rel, "\u2265")) return("geq")
  stop("Relation must be '\u2264' or '\u2265'")
}

bf_one_hypothesis <- function(k, n, boundary, relation) {
  dir <- relation_to_dir(relation)
  bf_binom_analytic_one(k = k, n = n, c = boundary, dir = dir)
}

# ---------------------------------------------------------------------------
# Exact Bayes-factor distributions (no simulation).
#
# For sample size n and data-generating probability p_true, the count
# k ~ Binomial(n, p_true), so there are exactly n + 1 possible outcomes, each
# with known probability dbinom(k, n, p_true) and an analytically computable
# log Bayes factor. That triple (k, weight, log BF) is the *exact* sampling
# distribution of the log BF for a single prediction. For k independent
# predictions, the joint log BF is the sum, whose distribution is the
# convolution of the per-prediction distributions.
# ---------------------------------------------------------------------------

# Exact per-prediction distribution of log BFs over all binomial outcomes.
single_pred_bf_atoms <- function(n, p_true, h0_ref, h0_relation, h1_ref, h1_relation) {
  k  <- 0:n
  w  <- dbinom(k, n, p_true)
  bf_h0 <- bf_one_hypothesis(k, n, h0_ref, h0_relation)
  bf_ha <- bf_one_hypothesis(k, n, h1_ref, h1_relation)

  log_h0 <- ifelse(is.finite(bf_h0) & bf_h0 > 0, log(bf_h0), NA_real_)
  log_ha <- ifelse(is.finite(bf_ha) & bf_ha > 0, log(bf_ha), NA_real_)
  log_ratio <- ifelse(is.finite(log_h0) & is.finite(log_ha), log_ha - log_h0, NA_real_)

  list(k = k, w = w,
       bf_h0 = bf_h0, bf_ha = bf_ha,
       bf_ratio = ifelse(is.finite(log_ratio), exp(log_ratio), NA_real_),
       log_h0 = log_h0, log_ha = log_ha, log_ratio = log_ratio)
}

# Conditional mean of a quantity given validity: E[value | valid] using weights.
atom_mean <- function(value, w) {
  ok <- is.finite(value)
  if (!any(ok)) return(NA_real_)
  sum(value[ok] * w[ok]) / sum(w[ok])
}

# Per-row computation for the one-group design: for one sample size, the exact
# joint distributions and summaries for predictions 1..n_cols (cumulative).
# Lifted verbatim from app_one_binom.r; only the function name changed.
compute_row_one_group <- function(p) {
  n_cols  <- p$n_cols
  n_value <- p$n_value
  log_thr <- p$log_thr
  n_draw  <- p$n_draw

  # 1) Exact per-prediction atom distributions over all binomial outcomes.
  # Predictions with identical parameters share one result (computed once).
  atoms_cache <- new.env(parent = emptyenv())
  atoms <- lapply(seq_len(n_cols), function(c) {
    col <- p$cols[[c]]
    key <- paste(c(sprintf("%.17g", c(n_value, col$p_true, col$h0_ref, col$h1_ref)),
                   utf8ToInt(col$h0_relation), utf8ToInt(col$h1_relation)), collapse = "|")
    if (is.null(atoms_cache[[key]])) {
      atoms_cache[[key]] <- single_pred_bf_atoms(
        n = n_value,
        p_true      = col$p_true,
        h0_ref      = col$h0_ref,
        h0_relation = col$h0_relation,
        h1_ref      = col$h1_ref,
        h1_relation = col$h1_relation
      )
    }
    atoms_cache[[key]]
  })

  valid_atoms <- function(value, w) {
    ok <- is.finite(value)
    list(value = value[ok], w = w[ok])
  }
  h0_v <- lapply(atoms, function(a) valid_atoms(a$log_h0,    a$w))
  ha_v <- lapply(atoms, function(a) valid_atoms(a$log_ha,    a$w))
  rt_v <- lapply(atoms, function(a) valid_atoms(a$log_ratio, a$w))

  # 2) Cumulative (joint) distributions via convolution across predictions.
  conv_h  <- as.numeric(p$conv_h)
  dist_h0 <- bf_conv_cumulative(lapply(h0_v, `[[`, "value"), lapply(h0_v, `[[`, "w"), h = conv_h)
  dist_ha <- bf_conv_cumulative(lapply(ha_v, `[[`, "value"), lapply(ha_v, `[[`, "w"), h = conv_h)
  dist_rt <- bf_conv_cumulative(lapply(rt_v, `[[`, "value"), lapply(rt_v, `[[`, "w"), h = conv_h)

  # 3) Exact means = running product of per-prediction conditional means.
  mean_h0_cum <- cumprod(vapply(atoms, function(a) atom_mean(a$bf_h0,    a$w), numeric(1)))
  mean_ha_cum <- cumprod(vapply(atoms, function(a) atom_mean(a$bf_ha,    a$w), numeric(1)))
  mean_rt_cum <- cumprod(vapply(atoms, function(a) atom_mean(a$bf_ratio, a$w), numeric(1)))

  # 3b) Single-prediction (not joint) medians: same grid convolution, one atom each.
  comp_med <- function(v) vapply(seq_len(n_cols), function(c)
    exp(conv_weighted_median(bf_conv_cumulative(list(v[[c]]$value), list(v[[c]]$w), h = conv_h)[[1]])), numeric(1))
  comp_med_h0 <- comp_med(h0_v); comp_med_ha <- comp_med(ha_v); comp_med_rt <- comp_med(rt_v)

  # 4) Display draws (natural log) from the exact cumulative distributions.
  log_bf_h0_cum    <- matrix(NA_real_, nrow = n_draw, ncol = n_cols)
  log_bf_ha_cum    <- matrix(NA_real_, nrow = n_draw, ncol = n_cols)
  log_bf_ratio_cum <- matrix(NA_real_, nrow = n_draw, ncol = n_cols)
  if (n_draw > 0) {
    for (c in seq_len(n_cols)) {
      sh0 <- conv_sample(dist_h0[[c]], n_draw)
      sha <- conv_sample(dist_ha[[c]], n_draw)
      srt <- conv_sample(dist_rt[[c]], n_draw)
      if (length(sh0) == n_draw) log_bf_h0_cum[, c]    <- sh0
      if (length(sha) == n_draw) log_bf_ha_cum[, c]    <- sha
      if (length(srt) == n_draw) log_bf_ratio_cum[, c] <- srt
    }
  }

  # 5) Frequentist power per prediction (cumulative across predictions).
  # Bonferroni: all c_end tests use alpha/c_end (standard Bonferroni for c_end tests).
  power_values <- vapply(seq_len(n_cols), function(c_end) {
    alpha_eff <- if (isTRUE(p$use_bonferroni)) p$alpha / c_end else p$alpha
    combine_powers(vapply(seq_len(c_end), function(c) {
      col <- p$cols[[c]]
      alternative_val <- if (identical(col$h1_relation, "\u2265")) "greater" else "less"
      exact_binom_power(
        n = n_value,
        p_true = col$p_true,
        p0 = col$h0_ref,
        alpha = alpha_eff,
        alternative = alternative_val
      )
    }, numeric(1)), p$conv_rule)
  }, numeric(1))

  summaries <- lapply(seq_len(n_cols), function(c) {
    a <- atoms[[c]]
    list(
      table = data.frame(
        Count        = a$k,
        Probability  = a$w,
        BF_H0        = a$bf_h0,
        BF_HA        = a$bf_ha,
        BF_HA_over_H0 = a$bf_ratio
      ),
      mean_bf_h0            = mean_h0_cum[c],
      mean_bf_ha            = mean_ha_cum[c],
      mean_bf_ratio         = mean_rt_cum[c],
      median_bf_h0          = exp(conv_weighted_median(dist_h0[[c]])),
      median_bf_ha          = exp(conv_weighted_median(dist_ha[[c]])),
      median_bf_ratio       = exp(conv_weighted_median(dist_rt[[c]])),
      median_log10_h0       = conv_weighted_median(dist_h0[[c]]) / log(10),
      median_log10_ha       = conv_weighted_median(dist_ha[[c]]) / log(10),
      median_log10_ratio    = conv_weighted_median(dist_rt[[c]]) / log(10),
      prop_above_threshold       = conv_prop_above(dist_ha[[c]], log_thr),
      prop_above_threshold_ratio = conv_prop_above(dist_rt[[c]], log_thr),
      comp_mean_bf_h0    = atom_mean(a$bf_h0,    a$w),
      comp_mean_bf_ha    = atom_mean(a$bf_ha,    a$w),
      comp_mean_bf_ratio = atom_mean(a$bf_ratio, a$w),
      comp_median_bf_h0    = comp_med_h0[c],
      comp_median_bf_ha    = comp_med_ha[c],
      comp_median_bf_ratio = comp_med_rt[c]
    )
  })

  list(
    log_bf_h0_cum    = log_bf_h0_cum,
    log_bf_ha_cum    = log_bf_ha_cum,
    log_bf_ratio_cum = log_bf_ratio_cum,
    power_values     = power_values,
    n_value          = n_value,
    summaries        = summaries
  )
}
