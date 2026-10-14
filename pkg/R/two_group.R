# Two-group design: each prediction compares a treatment group with a control
# group. Lifted verbatim from app_two_binom.r; the one difference is that
# shift_ref_by_wiggle is renamed (_two_group) because it clashes with the
# one-group helper of the same name, which clamps to [0, 1] instead of [-1, 1].

shift_ref_by_wiggle_two_group <- function(ref, relation, offset) {
  if (identical(relation, "\u2264")) return(clamp11(ref - offset))
  if (identical(relation, "\u2265")) return(clamp11(ref + offset))
  clamp11(ref)
}

# Prior probability of H_a under independent Uniform(0,1) priors on theta_c, theta_t.
# H_a: theta_t - theta_c {rel} h1_ref. Exact formula for the unit-square uniform.
ha_prior_vol_two_group <- function(h1_ref, rel) {
  if (is.na(h1_ref)) return(NA_real_)
  if (identical(rel, "\u2265")) {
    if (h1_ref >= 0) (1 - h1_ref)^2 / 2       # area above diagonal, ref >= 0
    else             1 - h1_ref^2 / 2           # area above diagonal, ref < 0
  } else {
    if (h1_ref <= 0) (1 + h1_ref)^2 / 2        # area below diagonal, ref <= 0
    else             1 - (1 - h1_ref)^2 / 2    # area below diagonal, ref > 0
  }
}

# ===========================================================================
# Exact two-group Bayes-factor engine (no simulation).
#
# Each prediction draws two independent counts, k_ctrl ~ Binomial(N, p_ctrl)
# and k_exp ~ Binomial(N, p_exp), so the outcome space is the (N+1) x (N+1)
# grid of pairs, each with an exactly known probability. The order-constrained
# encompassing Bayes factor for the difference d = theta_exp - theta_ctrl is
#
#     BF = P_posterior(constraint) / P_prior(constraint),
#
# with independent Beta posteriors. P(constraint) is a one-dimensional integral
# of one Beta density against the other Beta's tail, computed deterministically
# by quadrature (this replaces the Monte-Carlo multinomineq::bf_binom). The
# integrand factorizes into a control-density part and an experimental-tail
# part, so the BF over the whole pair grid is a single matrix product.
# The joint BF across predictions is then the convolution of the per-prediction
# log-BF distributions, exactly as in the one-group app.
# ===========================================================================

# BF for every (kc, ke) pair on the grid kc_vec x ke_vec. Returns a
# length(kc_vec) x length(ke_vec) matrix. relation "\u2265": d >= cutoff; "\u2264": d <= cutoff.
bf_two_group_matrix <- function(kc_vec, ke_vec, n, cutoff, relation,
                                G = max(2048L, 32L * ceiling(sqrt(n)))) {
  ge <- identical(relation, "\u2265")
  xs <- (seq_len(G) - 0.5) / G
  dx <- 1 / G
  xt <- xs + cutoff

  # control posterior densities: rows = kc, cols = grid
  Dc <- outer(kc_vec, xs, function(kc, x) dbeta(x, kc + 1, n - kc + 1))
  # experimental posterior tail at x + cutoff: rows = ke, cols = grid
  Te <- outer(ke_vec, xt, function(ke, x) {
    p <- pbeta(x, ke + 1, n - ke + 1)
    if (ge) 1 - p else p
  })

  num <- (Dc %*% t(Te)) * dx                    # |kc| x |ke| posterior probabilities
  # prior: theta_ctrl, theta_exp ~ Uniform(0,1) -> prior prob is a scalar
  pri <- if (ge) 1 - punif(xt) else punif(xt)
  den <- sum(pri) * dx
  if (!is.finite(den) || den <= 0) return(matrix(NA_real_, length(kc_vec), length(ke_vec)))
  num / den
}

# Single-pair BF with potentially unequal group sizes (nc != ne).
# Same quadrature approach as bf_two_group_matrix but accepts separate nc, ne.
bf_two_group_single <- function(kc, ke, nc, ne, cutoff, relation,
                                G = max(4096L, 64L * ceiling(sqrt(max(nc, ne))))) {
  ge <- identical(relation, "\u2265")
  xs <- (seq_len(G) - 0.5) / G
  dx <- 1 / G
  xt <- xs + cutoff
  dc <- dbeta(xs, kc + 1, nc - kc + 1)
  pe <- pbeta(xt, ke + 1, ne - ke + 1)
  te <- if (ge) 1 - pe else pe
  num <- sum(dc * te) * dx
  pri <- if (ge) pmax(0, 1 - xt) else pmin(1, xt)
  den <- sum(pri) * dx
  if (!is.finite(den) || den <= 0) return(NA_real_)
  num / den
}

# Exact per-prediction distribution of the (H0, Ha, ratio) log Bayes factors
# over the truncated grid of count pairs.
single_pred_2grp_atoms <- function(n, p_ctrl, p_exp,
                                   h0_ref, h0_relation, h1_ref, h1_relation,
                                   w_tol = 1e-12, G = NULL) {
  kc_all <- 0:n; ke_all <- 0:n
  wc <- dbinom(kc_all, n, p_ctrl); we <- dbinom(ke_all, n, p_exp)
  kc <- kc_all[wc >= w_tol * max(wc)]
  ke <- ke_all[we >= w_tol * max(we)]
  wc <- dbinom(kc, n, p_ctrl); we <- dbinom(ke, n, p_exp)

  g_arg <- if (!is.null(G)) G else max(2048L, 32L * ceiling(sqrt(n)))
  W <- outer(wc, we)                            # joint probabilities, |kc| x |ke|
  bf_h0 <- bf_two_group_matrix(kc, ke, n, h0_ref, h0_relation, G = g_arg)
  bf_ha <- bf_two_group_matrix(kc, ke, n, h1_ref, h1_relation, G = g_arg)

  w   <- as.vector(W)
  bh0 <- as.vector(bf_h0)
  bha <- as.vector(bf_ha)
  log_h0 <- ifelse(is.finite(bh0) & bh0 > 0, log(bh0), NA_real_)
  log_ha <- ifelse(is.finite(bha) & bha > 0, log(bha), NA_real_)
  log_ratio <- ifelse(is.finite(log_h0) & is.finite(log_ha), log_ha - log_h0, NA_real_)

  list(kc = kc, ke = ke, w = w,
       bf_h0 = bh0, bf_ha = bha,
       bf_ratio = ifelse(is.finite(log_ratio), exp(log_ratio), NA_real_),
       log_h0 = log_h0, log_ha = log_ha, log_ratio = log_ratio)
}

# Exact frequentist power: deterministic two-proportion z-test decision summed
# over the truncated outcome grid weighted by the exact joint probabilities.
two_group_power_exact <- function(n_ctrl, n_exp, p_ctrl, p_exp,
                                  alpha = 0.05, alternative = "greater",
                                  delta = 0, w_tol = 1e-12) {
  kc_all <- 0:n_ctrl; ke_all <- 0:n_exp
  wc <- dbinom(kc_all, n_ctrl, p_ctrl); we <- dbinom(ke_all, n_exp, p_exp)
  kc <- kc_all[wc >= w_tol * max(wc)]
  ke <- ke_all[we >= w_tol * max(we)]
  wc <- dbinom(kc, n_ctrl, p_ctrl); we <- dbinom(ke, n_exp, p_exp)

  KC <- matrix(kc, length(kc), length(ke))
  KE <- matrix(ke, length(kc), length(ke), byrow = TRUE)
  ph_ctrl <- KC / n_ctrl
  ph_exp  <- KE / n_exp
  # When delta != 0 the null is H0: diff = delta, so use unpooled SE.
  # Unpooled SE is also used for delta = 0 for consistency.
  se <- sqrt(ph_ctrl * (1 - ph_ctrl) / n_ctrl + ph_exp * (1 - ph_exp) / n_exp)
  # se = 0 when both groups are all-or-nothing: treat as no evidence (z = 0).
  z  <- ifelse(se > 0, (ph_exp - ph_ctrl - delta) / se, 0)
  pval <- switch(
    alternative,
    greater = pnorm(z, lower.tail = FALSE),
    less    = pnorm(z, lower.tail = TRUE),
    2 * pnorm(-abs(z))
  )
  rej <- is.finite(pval) & pval <= alpha
  W <- outer(wc, we)
  sum(W[rej]) / sum(W)
}

# Per-row computation for the two-group design. Lifted verbatim from
# app_two_binom.r; only the function name changed.
compute_row_two_group <- function(p) {
  n_cols  <- p$n_cols
  n_value <- p$n_value
  log_thr <- p$log_thr
  n_draw  <- p$n_draw
  w_tol   <- p$w_tol
  conv_h  <- p$conv_h  %||% 0.01
  quad_G_raw <- p$quad_G %||% "auto"
  quad_G  <- if (identical(quad_G_raw, "auto")) NULL else as.integer(quad_G_raw)

  # 1) Exact per-prediction distributions over the truncated (kc, ke) grid.
  # Predictions with identical parameters share one result (computed once).
  atoms_cache <- new.env(parent = emptyenv())
  atoms <- lapply(seq_len(n_cols), function(c) {
    col <- p$cols[[c]]
    key <- paste(c(sprintf("%.17g", c(n_value, col$p_ctrl, col$p_exp, col$h0_ref, col$h1_ref)),
                   utf8ToInt(col$h0_relation), utf8ToInt(col$h1_relation)), collapse = "|")
    if (is.null(atoms_cache[[key]])) {
      atoms_cache[[key]] <- single_pred_2grp_atoms(
        n = n_value,
        p_ctrl = col$p_ctrl, p_exp = col$p_exp,
        h0_ref = col$h0_ref, h0_relation = col$h0_relation,
        h1_ref = col$h1_ref, h1_relation = col$h1_relation,
        w_tol  = w_tol, G = quad_G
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

  # 2) Joint (cumulative) distributions via convolution across predictions.
  dist_h0 <- bf_conv_cumulative(lapply(h0_v, `[[`, "value"), lapply(h0_v, `[[`, "w"), h = conv_h)
  dist_ha <- bf_conv_cumulative(lapply(ha_v, `[[`, "value"), lapply(ha_v, `[[`, "w"), h = conv_h)
  dist_rt <- bf_conv_cumulative(lapply(rt_v, `[[`, "value"), lapply(rt_v, `[[`, "w"), h = conv_h)

  # 3) Exact joint means = running product of per-prediction conditional means.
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

  # 5) Frequentist power per prediction (cumulative product).
  # Bonferroni: all c_end tests use alpha/c_end (standard Bonferroni for c_end tests).
  single_powers <- vapply(seq_len(n_cols), function(c_end) {
    alpha_eff <- if (isTRUE(p$use_bonferroni)) p$alpha / c_end else p$alpha
    combine_powers(vapply(seq_len(c_end), function(c) {
      col <- p$cols[[c]]
      alternative_val <- if (identical(col$h1_relation, "\u2265")) "greater" else "less"
      two_group_power_exact(
        n_ctrl = n_value, n_exp = n_value,
        p_ctrl = col$p_ctrl, p_exp = col$p_exp,
        alpha = alpha_eff, alternative = alternative_val,
        delta = col$h0_ref %||% 0, w_tol = w_tol
      )
    }, numeric(1)), p$conv_rule)
  }, numeric(1))

  summaries <- lapply(seq_len(n_cols), function(c) {
    list(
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
      comp_mean_bf_h0    = atom_mean(atoms[[c]]$bf_h0,    atoms[[c]]$w),
      comp_mean_bf_ha    = atom_mean(atoms[[c]]$bf_ha,    atoms[[c]]$w),
      comp_mean_bf_ratio = atom_mean(atoms[[c]]$bf_ratio, atoms[[c]]$w),
      comp_median_bf_h0    = comp_med_h0[c],
      comp_median_bf_ha    = comp_med_ha[c],
      comp_median_bf_ratio = comp_med_rt[c]
    )
  })

  list(
    log_bf_h0_cum    = log_bf_h0_cum,
    log_bf_ha_cum    = log_bf_ha_cum,
    log_bf_ratio_cum = log_bf_ratio_cum,
    power_values     = single_powers,
    n_value          = n_value,
    summaries        = summaries,
    atoms            = atoms
  )
}
