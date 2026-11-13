#' A theory that is only partly correct: violated predictions
#'
#' Studies what happens to the joint Bayes factor and to the frequentist test
#' when some of the `k` predictions are violated. `m` of the `k` independent
#' predictions are violated (their true parameter lies on the side of `H_0`),
#' the other `k - m` are correct. For every combination of the number of
#' violated predictions `m`, their true parameter `theta_v` and the sample size
#' `n`, the function returns the exact distribution of `BF(jH_A vs UBM)` (median,
#' quartiles, density) and the exact joint probabilities of the two decisions:
#' the Bayes factor exceeds `tau`, and the frequentist test decides for `jH_A`
#' (all tests significant, or at least one for `rule = "any"`).
#'
#' From these the function reports the probability that the two decisions agree
#' (`agree`) and that they disagree (`disagree`). `bf_only` is the probability
#' that the Bayes factor supports `jH_A` while the test does not (the
#' definition of a disagreement in the manuscript), `test_only` the reverse.
#' Nothing is simulated: the predictions are independent, so the distribution of
#' the log Bayes factor is a convolution (computed with the FFT) and the
#' frequentist decision restricts the outcomes of each prediction.
#'
#' One group: every prediction is `H_0: theta <= theta0` against
#' `H_A: theta > theta0`; the correct predictions have the true proportion
#' `theta`, the violated ones `theta_v` (at most `theta0`). Two groups: every
#' prediction compares an experimental with a control group,
#' `H_0: theta_exp - theta_ctrl <= cutoff` against
#' `H_A: theta_exp - theta_ctrl > cutoff`; the control group has the true
#' proportion `theta_ctrl` everywhere, the experimental group `theta_exp` in the
#' correct predictions, and in the violated ones the difference to the control
#' group is `theta_v` (at most `cutoff`). The Bayes factors are computed in log
#' space, so strongly violated predictions with large samples do not underflow.
#'
#' @inheritParams power_grid
#' @param n Sample size per prediction (per group in the two-group design); a
#'   vector of whole numbers.
#' @param k Number of joint predictions; one or several whole numbers of at least 2 (one block per `k`).
#'   Combinations with `m > k` are skipped.
#' @param m Number of violated predictions; a vector of whole numbers between 0
#'   and `k`. With `m = 0` the theory is fully correct (the `theta_v` column is
#'   then `NA`).
#' @param theta_v Strength of the violation; a vector. One group: the true
#'   proportion of the violated predictions (between 0 and `theta0`). Two
#'   groups: the true difference `theta_exp - theta_ctrl` of the violated
#'   predictions (at most `cutoff`; `theta_ctrl + theta_v` must lie in (0, 1)).
#'   Ignored when `m` is 0 only.
#' @param theta True proportion of the correct predictions in the one-group
#'   design (as in [power_grid()]).
#'
#' @return A data frame of class `manypred_violations` with one row per
#'   combination of `m`, `theta_v` and `n` and the columns `m`, `theta_v`, `n`,
#'   `median_log10`, `q25`, `q75` (median and quartiles of `log10 BF(jH_A vs
#'   UBM)`), `p_bf` (probability that the Bayes factor exceeds `tau`), `p_test`
#'   (probability that the test decides for `jH_A`), `agree`, `disagree`,
#'   `bf_only` and `test_only`. The densities are kept for the plot. Use
#'   [plot()][plot.manypred_violations] to draw it.
#'
#' @examples
#' # 27 correct predictions (theta = 0.6) and three violated ones
#' v <- violated_predictions(n = c(20, 100), k = 30, m = 3, theta_v = c(0.3, 0.45))
#' v
#' \donttest{
#' plot(v)
#' }
#' @export
violated_predictions <- function(n, k, m, theta_v,
                                 design = c("one_group", "two_group"),
                                 theta = 0.6, theta0 = 0.5,
                                 theta_ctrl = 0.5, theta_exp = 0.6, cutoff = 0,
                                 alpha = 0.05, bonferroni = FALSE, rule = c("all", "any"),
                                 tau = 10, epsilon = 1e-10,
                                 h = 0.01, w_tol = 1e-12, quad_g = NULL) {
  design <- match.arg(design)
  rule <- match.arg(rule)
  check_whole(n, "n")
  if (!is.numeric(k) || length(k) < 1L || anyNA(k) || any(k != round(k)) || any(k < 2)) {
    stop("`k` must be whole numbers of at least 2.", call. = FALSE)
  }
  if (!is.numeric(m) || length(m) < 1L || anyNA(m) || any(m != round(m)) || any(m < 0 | m > max(k))) {
    stop("`m` must be whole numbers between 0 and `k`.", call. = FALSE)
  }
  check_scalar(alpha, "alpha", lower = 0, upper = 1)
  check_scalar(tau, "tau", lower = 0, upper = Inf)
  check_scalar(epsilon, "epsilon", lower = 0, upper = 1)
  check_scalar(h, "h", lower = 0, upper = Inf)
  if (!is.logical(bonferroni) || length(bonferroni) != 1L || is.na(bonferroni)) {
    stop("`bonferroni` must be TRUE or FALSE.", call. = FALSE)
  }
  if (any(m > 0)) {
    if (missing(theta_v) || !is.numeric(theta_v) || length(theta_v) < 1L || anyNA(theta_v)) {
      stop("`theta_v` (strength of the violation) is needed when some predictions are violated.", call. = FALSE)
    }
  } else {
    theta_v <- NA_real_
  }
  if (design == "one_group") {
    check_scalar(theta0, "theta0", lower = 0, upper = 1)
    check_scalar(theta, "theta", lower = 0, upper = 1)
    if (theta <= theta0) stop("`theta` of the correct predictions must exceed `theta0`.", call. = FALSE)
    if (any(m > 0) && any(theta_v <= 0 | theta_v > theta0)) {
      stop("`theta_v` must lie above 0 and not above `theta0` (the violated predictions).", call. = FALSE)
    }
  } else {
    check_scalar(theta_ctrl, "theta_ctrl", lower = 0, upper = 1)
    check_scalar(theta_exp, "theta_exp", lower = 0, upper = 1)
    check_scalar(cutoff, "cutoff", lower = -1, upper = 1)
    if (theta_exp - theta_ctrl <= cutoff) {
      stop("The correct predictions need `theta_exp - theta_ctrl` above `cutoff`.", call. = FALSE)
    }
    if (any(m > 0) && (any(theta_v > cutoff) || any(theta_ctrl + theta_v <= 0 | theta_ctrl + theta_v >= 1))) {
      stop("`theta_v` must be at most `cutoff` and keep `theta_ctrl + theta_v` inside (0, 1).", call. = FALSE)
    }
  }

  ks <- sort(unique(as.integer(k)))
  grid <- do.call(rbind, lapply(ks, function(ki) do.call(rbind, lapply(sort(unique(as.integer(m)))[sort(unique(as.integer(m))) <= ki], function(mi) {
    tv <- if (mi == 0L) NA_real_ else unique(theta_v)
    expand.grid(k = ki, m = mi, theta_v = tv, n = sort(unique(as.integer(n))), KEEP.OUT.ATTRS = FALSE)
  }))))
  rows <- vector("list", nrow(grid)); dens <- vector("list", nrow(grid))
  cache <- new.env(parent = emptyenv())       # outcomes per (n, true parameter) are shared by all scenarios
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    sc <- viol_scenario(design, n = g$n, k = g$k, m = g$m, theta_v = g$theta_v,
                        theta = theta, theta0 = theta0, theta_ctrl = theta_ctrl, theta_exp = theta_exp,
                        cutoff = cutoff, alpha = alpha, bonferroni = bonferroni, rule = rule,
                        tau = tau, epsilon = epsilon, h = h, w_tol = w_tol, quad_g = quad_g, cache = cache)
    rows[[i]] <- data.frame(k = g$k, m = g$m, theta_v = g$theta_v, n = g$n,
                            median_log10 = sc$median_log10, q25 = sc$q25, q75 = sc$q75,
                            p_bf = sc$p_bf, p_test = sc$p_test, agree = sc$agree,
                            disagree = sc$disagree, bf_only = sc$bf_only, test_only = sc$test_only)
    dens[[i]] <- viol_density(sc$full)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "dens") <- dens
  attr(out, "settings") <- list(design = design, k = ks, theta = theta, theta0 = theta0,
                                theta_ctrl = theta_ctrl, theta_exp = theta_exp, cutoff = cutoff,
                                alpha = alpha, bonferroni = bonferroni, rule = rule, tau = tau,
                                epsilon = epsilon)
  class(out) <- c("manypred_violations", "data.frame")
  out
}

# Selecting rows keeps the densities (so the result can still be plotted); selecting columns gives a plain data frame.
#' @export
`[.manypred_violations` <- function(x, i, j, ..., drop = FALSE) {
  s <- attr(x, "settings"); dens <- attr(x, "dens")
  out <- NextMethod()
  if (!missing(j) || !is.data.frame(out)) {
    class(out) <- setdiff(class(out), "manypred_violations")
    attr(out, "settings") <- NULL; attr(out, "dens") <- NULL
    return(out)
  }
  rows <- if (missing(i)) seq_len(nrow(x)) else seq_len(nrow(x))[i]
  attr(out, "settings") <- s; attr(out, "dens") <- dens[rows]
  out
}

#' @export
print.manypred_violations <- function(x, ...) {
  s <- attr(x, "settings")
  if (is.null(s)) return(invisible(print.data.frame(x, ...)))
  cat(sprintf("<manypred_violations> %s design, k = %s, tau = %g, alpha = %g%s, %s\n",
              s$design, paste(s$k, collapse = ", "), s$tau, s$alpha, if (s$bonferroni) " (Bonferroni)" else "",
              if (identical(s$rule, "any")) "at least one test significant" else "all tests significant"))
  show <- x[, c(if (length(s$k) > 1L) "k", "m", "theta_v", "n", "median_log10", "p_bf", "p_test", "agree", "disagree")]
  print.data.frame(show, digits = 4, ...)
  invisible(x)
}

# ---- engine -----------------------------------------------------------------

# Log-probability mass on a grid of width h (natural log units); weights are normalised.
viol_dense <- function(v, wt, h) {
  keep <- wt >= 1e-12 * sum(wt)
  v <- v[keep]; wt <- wt[keep]
  idx <- round(v / h)
  off <- min(idx)
  pmf <- numeric(max(idx) - off + 1L)
  ag <- tapply(wt / sum(wt), idx - off + 1L, sum)
  pmf[as.integer(names(ag))] <- as.numeric(ag)
  list(off = off, pmf = pmf)
}

# Distribution of a sum of independent log Bayes factors. `classes` is a list of
# list(value, w, count): `count` identical predictions, handled as a power in the Fourier domain.
viol_conv <- function(classes, h) {
  d <- lapply(classes, function(cl) c(viol_dense(cl$value, cl$w, h), list(count = cl$count)))
  len <- sum(vapply(d, function(x) x$count * (length(x$pmf) - 1L), numeric(1))) + 1
  nf <- nextn(len, c(2L, 3L, 5L)); prod_f <- 1
  for (x in d) prod_f <- prod_f * fft(c(x$pmf, numeric(nf - length(x$pmf))))^x$count
  r <- pmax(Re(fft(prod_f, inverse = TRUE)) / nf, 0)[seq_len(len)]
  list(off = sum(vapply(d, function(x) x$count * x$off, numeric(1))), pmf = r, h = h)
}

viol_above <- function(d, log_thr) {
  s <- sum(d$pmf)
  if (s <= 0) return(0)
  sum(d$pmf[conv_values(d) > log_thr]) / s
}

viol_quantile <- function(d, p) {
  v <- conv_values(d)
  cs <- cumsum(d$pmf) / sum(d$pmf)
  v[which(cs >= p)[1L]]
}

# Density of log10 BF for the plot (from the exact distribution), scaled to a maximum of 1.
viol_density <- function(d, n = 120) {
  v <- conv_values(d) / log(10); p <- d$pmf / sum(d$pmf)
  keep <- p > 1e-14; v <- v[keep]; p <- p[keep] / sum(p[keep])
  mu <- sum(p * v); s <- sqrt(sum(p * (v - mu)^2))
  q <- function(pr) v[which(cumsum(p) >= pr)[1L]]
  iqr <- q(0.75) - q(0.25)
  bw <- max(0.4 * min(s, if (iqr > 0) iqr / 1.34 else s), 5 * d$h / log(10), 1e-6)
  dn <- stats::density(v, weights = p, bw = bw, n = n, from = q(0.0005) - 3 * bw, to = q(0.9995) + 3 * bw)
  data.frame(x = dn$x, d = dn$y / max(dn$y))
}

# Exact outcomes of one prediction (log BF of H_A vs UBM, probability, test decision), one group.
viol_atoms_one <- function(n, p_true, theta0, h1, a_eff) {
  kk <- 0:n
  log_ha <- suppressWarnings(pbeta(h1, kk + 1, n - kk + 1, lower.tail = FALSE, log.p = TRUE)) - log1p(-h1)
  list(value = log_ha, w = dbinom(kk, n, p_true),
       sig = pbinom(kk - 1L, n, theta0, lower.tail = FALSE) <= a_eff)
}

# Same for two groups: all count pairs on the truncated grid, quadrature in log space.
viol_atoms_two <- function(n, p_ctrl, p_exp, h1, delta, a_eff, w_tol, G) {
  kc_all <- 0:n; ke_all <- 0:n
  wc <- dbinom(kc_all, n, p_ctrl); we <- dbinom(ke_all, n, p_exp)
  kc <- kc_all[wc >= w_tol * max(wc)]; ke <- ke_all[we >= w_tol * max(we)]
  wc <- dbinom(kc, n, p_ctrl); we <- dbinom(ke, n, p_exp)
  G <- if (is.null(G)) max(2048L, 32L * ceiling(sqrt(n))) else as.integer(G)
  xs <- (seq_len(G) - 0.5) / G; dx <- 1 / G; xt <- xs + h1
  log_dc <- t(vapply(kc, function(k) dbeta(xs, k + 1, n - k + 1, log = TRUE), numeric(G)))
  log_te <- t(vapply(ke, function(k) suppressWarnings(
    pbeta(pmin(pmax(xt, 0), 1), k + 1, n - k + 1, lower.tail = FALSE, log.p = TRUE)), numeric(G)))
  rc <- apply(log_dc, 1, max); re <- apply(log_te, 1, max)
  rc[!is.finite(rc)] <- 0; re[!is.finite(re)] <- 0
  M <- (exp(log_dc - rc) %*% t(exp(log_te - re))) * dx
  den <- sum(1 - punif(xt)) * dx
  log_ha <- log(M) + outer(rc, re, "+") - log(den)
  KC <- matrix(kc, length(kc), length(ke)); KE <- matrix(ke, length(kc), length(ke), byrow = TRUE)
  ph_c <- KC / n; ph_e <- KE / n
  se <- sqrt(ph_c * (1 - ph_c) / n + ph_e * (1 - ph_e) / n)
  z <- ifelse(se > 0, (ph_e - ph_c - delta) / se, 0)
  list(value = as.vector(log_ha), w = as.vector(outer(wc, we)),
       sig = as.vector(pnorm(z, lower.tail = FALSE) <= a_eff))
}

# One scenario (k predictions, m violated): distribution of BF(jH_A vs UBM) and the 2 x 2 table of decisions.
# Per-prediction outcomes depend only on n and the true parameters, not on m: computed once per grid and reused.
viol_cached <- function(cache, key, fn) {
  if (is.null(cache)) return(fn())
  if (is.null(cache[[key]])) assign(key, fn(), envir = cache)
  get(key, envir = cache)
}

viol_scenario <- function(design, n, k, m, theta_v, theta, theta0, theta_ctrl, theta_exp, cutoff,
                          alpha, bonferroni, rule, tau, epsilon, h, w_tol, quad_g, cache = NULL) {
  a_eff <- if (bonferroni) alpha / k else alpha
  counts <- c(k - m, m)
  cls <- list()
  for (j in 1:2) if (counts[j] > 0L) {
    at <- if (design == "one_group") {
      viol_atoms_one(n, if (j == 1L) theta else theta_v, theta0, clamp01(theta0 + epsilon), a_eff)
    } else {
      p_exp <- if (j == 1L) theta_exp else theta_ctrl + theta_v
      viol_cached(cache, sprintf("%d|%.15g|%.15g|%.15g|%.15g|%.15g|%g|%s", n, theta_ctrl, p_exp, cutoff, epsilon, a_eff, w_tol, format(quad_g)),
                  function() viol_atoms_two(n, theta_ctrl, p_exp, clamp11(cutoff + epsilon), cutoff, a_eff, w_tol, quad_g))
    }
    ok <- is.finite(at$value)
    cls[[length(cls) + 1L]] <- list(value = at$value[ok], w = at$w[ok], sig = at$sig[ok], count = counts[j])
  }
  full <- viol_conv(cls, h)
  log_thr <- log(tau)
  p_bf <- viol_above(full, log_thr)
  restricted <- function(use_sig) {
    cl2 <- lapply(cls, function(cl) {
      keep <- if (use_sig) cl$sig else !cl$sig
      list(value = cl$value, w = cl$w * keep, count = cl$count)
    })
    mass <- prod(vapply(cl2, function(cl) sum(cl$w)^cl$count, numeric(1)))
    if (mass <= 0) return(list(mass = 0, p_bf = 0))
    cl2 <- lapply(cl2, function(cl) { keep <- cl$w > 0; list(value = cl$value[keep], w = cl$w[keep], count = cl$count) })
    list(mass = mass, p_bf = mass * viol_above(viol_conv(cl2, h), log_thr))
  }
  if (identical(rule, "all")) {
    r <- restricted(TRUE); p_test <- r$mass; both <- r$p_bf
  } else {
    r <- restricted(FALSE); p_test <- 1 - r$mass; both <- p_bf - r$p_bf
  }
  tab <- pmax(c(both = both, bf_only = p_bf - both, test_only = p_test - both,
                neither = 1 - p_bf - p_test + both), 0)
  list(full = full, p_bf = p_bf, p_test = p_test,
       agree = unname(tab["both"] + tab["neither"]), disagree = unname(tab["bf_only"] + tab["test_only"]),
       bf_only = unname(tab["bf_only"]), test_only = unname(tab["test_only"]),
       median_log10 = viol_quantile(full, 0.5) / log(10),
       q25 = viol_quantile(full, 0.25) / log(10), q75 = viol_quantile(full, 0.75) / log(10))
}

# ---- plot -------------------------------------------------------------------

#' Plot violated predictions
#'
#' One block per number of violated predictions `m`. Left: the distribution of
#' `BF(jH_A vs UBM)` (half violin, box with median and quartiles) for every
#' combination of the strength of the violation `theta_v` (groups) and the
#' sample size (rows, darker colour for larger `n`); the dashed line marks
#' `tau`. Right: how often the Bayes factor and the frequentist test agree or
#' disagree, as in the manuscript's figure on partly correct theories.
#'
#' @param x A `manypred_violations` object from [violated_predictions()].
#' @param show What the right panel shows: `"agree"` (default; the test and the
#'   Bayes factor decide the same), `"disagree"` (they decide differently) or
#'   `"bf_only"` (the Bayes factor supports `jH_A`, the test does not).
#' @param x_scale `"same"` (default): all blocks share one horizontal axis, so that they
#'   are comparable; `"separate"`: every block (number of violated predictions) gets its
#'   own axis range, which uses the space better when the blocks differ a lot.
#' @param ... Not used.
#' @return A `ggplot` object (a patchwork). Needs the ggplot2, ggtext and
#'   patchwork packages.
#' @examples
#' \donttest{
#' v <- violated_predictions(n = c(20, 100, 500), k = 30, m = 3, theta_v = c(0.2, 0.3, 0.4, 0.45))
#' plot(v)
#' }
#' @export
plot.manypred_violations <- function(x, show = c("agree", "disagree", "bf_only"),
                                     x_scale = c("same", "separate"),
                                     layout = c("blocks", "one"), ...) {
  need_ggplot2()
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("This plot needs the patchwork package: install.packages(\"patchwork\").", call. = FALSE)
  }
  show <- match.arg(show)
  x_scale <- match.arg(x_scale)
  layout <- match.arg(layout)
  s <- attr(x, "settings"); dens <- attr(x, "dens")
  rows <- as.data.frame(x); rows$id <- seq_len(nrow(rows))
  y_lab <- if (s$design == "one_group") {
    expression(paste("True ", theta, " of the violated predictions"))
  } else {
    expression(paste("True difference ", (theta[t] - theta[c]), " of the violated predictions"))
  }
  viol_plot_core(rows, dens, show, s$tau, x_scale, layout, y_lab)$plot
}

# Plot of violated-predictions scenarios. "blocks": one block per number of violated predictions m (colour = N).
# "one": all m in a single plot (colour = m, N as rows). Left: half violins of BF(jH_A vs UBM) with box (median, quartiles);
# right: agreement / disagreement of the Bayes factor and the frequentist test.
viol_plot_core <- function(rows, dens, show, tau, x_scale, layout, y_lab) {
  ns <- sort(unique(rows$n)); ms_all <- sort(unique(rows$m))
  one <- identical(layout, "one") && length(ms_all) > 1L
  m_cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
  pal <- if (one) stats::setNames(rep_len(m_cols, length(ms_all)), as.character(ms_all)) else
    stats::setNames(grDevices::colorRampPalette(c("#a9c4f5", "#1e3a8a"))(length(ns)), as.character(ns))
  # "compressed": signed power of log10 BF, so that large |log10 BF| take little room and the region around BF = 1 stays readable
  tx <- function(v) sign(v) * abs(v)^0.4
  xinfo <- function(dl) {         # range and marks of the horizontal axis for a list of densities
    r_raw <- range(unlist(lapply(dl, function(d) range(d$x))), 0, log10(tau)); r <- tx(r_raw)
    list(xr = r + c(-0.04, 0.04) * diff(r), xb = viol_x_breaks(r_raw, tx))
  }
  xall <- xinfo(dens)
  show_lab <- switch(show, agree = "P(agreement)", bf_only = "P(BF supports, test does not)", "P(disagreement)")
  blocks <- list()                      # one block per (k, m); with layout "one" one block per k holding all m
  for (kk in sort(unique(rows$k))) {
    mk <- sort(unique(rows$m[rows$k == kk]))
    if (one && length(mk) > 1L) blocks[[length(blocks) + 1L]] <- list(k = kk, ms = mk)
    else for (mm in mk) blocks[[length(blocks) + 1L]] <- list(k = kk, ms = mm)
  }
  plots <- list(); heights <- numeric(0)
  for (blk in blocks) {
    mb <- blk$ms; k <- blk$k; multi <- length(mb) > 1L
    d <- rows[rows$k == k & rows$m %in% mb, , drop = FALSE]
    xi <- if (identical(x_scale, "separate")) xinfo(dens[d$id]) else xall
    groups <- sort(unique(d$theta_v), decreasing = TRUE, na.last = TRUE)       # top group = largest strength
    d$y <- NA_real_; y0 <- 0; centers <- numeric(0)
    for (g in rev(groups)) {                                               # build from the bottom
      idx <- if (is.na(g)) which(is.na(d$theta_v)) else which(d$theta_v == g)
      nn <- sort(unique(d$n[idx]))
      d$y[idx] <- y0 + match(d$n[idx], nn) - 1
      centers <- c(centers, mean(unique(d$y[idx]))); y0 <- y0 + length(nn) + 0.9
    }
    glab <- vapply(rev(groups), function(g) if (is.na(g)) "none" else formatC(g, format = "f", digits = 2), "")
    d$m_f <- as.character(d$m); d$n_f <- as.character(d$n)
    d$key <- if (one) d$m_f else d$n_f
    poly <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
      dd <- dens[[d$id[i]]]
      data.frame(id = d$id[i], px = tx(c(dd$x, rev(dd$x))), py = d$y[i] + c(0.82 * dd$d, rep(0, nrow(dd))), key = d$key[i])
    }))
    M <- length(mb); bh <- 0.30 / M; jj <- match(d$m, mb)                   # box strips: one per m in the same row
    d$ymax_b <- d$y - 0.12 - (jj - 1) * bh
    d$ymin_b <- d$ymax_b - bh * (if (M > 1) 0.85 else 1)
    d$q25t <- tx(d$q25); d$q75t <- tx(d$q75); d$medt <- tx(d$median_log10)
    d$val <- d[[switch(show, agree = "agree", bf_only = "bf_only", "disagree")]]
    d$grp <- paste(ifelse(is.na(d$theta_v), "none", as.character(d$theta_v)), d$m)
    ylim <- c(-0.7, max(d$y) + 1.1)
    ttl <- if (multi) sprintf("All numbers of violated predictions (k = %d)", k) else sprintf("%d of %d predictions violated", mb, k)
    left <- ggplot2::ggplot() +
      ggplot2::geom_vline(xintercept = 0, colour = "#cbd5e1", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = tx(log10(tau)), linetype = "dashed", colour = "#475569", linewidth = 0.4) +
      ggplot2::geom_polygon(data = poly, ggplot2::aes(x = px, y = py, group = id, fill = key, colour = key),
                            alpha = if (one) 0.42 else 0.55, linewidth = 0.3) +
      ggplot2::geom_rect(data = d, ggplot2::aes(xmin = q25t, xmax = q75t, ymin = ymin_b, ymax = ymax_b, colour = key),
                         fill = "white", linewidth = if (one) 0.45 else 0.3, show.legend = FALSE) +
      ggplot2::geom_segment(data = d, ggplot2::aes(x = medt, xend = medt, y = ymin_b, yend = ymax_b),
                            colour = "#1e293b", linewidth = 0.5) +
      ggplot2::scale_fill_manual(values = pal, breaks = if (one) as.character(mb) else ggplot2::waiver(), name = "Violated predictions (m)", guide = if (one) "legend" else "none") +
      ggplot2::scale_colour_manual(values = pal, guide = "none") +
      ggplot2::scale_x_continuous(breaks = tx(xi$xb), labels = viol_axis_labels(xi$xb), limits = xi$xr, expand = c(0, 0)) +
      ggplot2::scale_y_continuous(breaks = unique(d$y), labels = d$n[match(unique(d$y), d$y)], limits = ylim, expand = c(0, 0)) +
      ggplot2::labs(x = bquote("BF(j" * H[A] ~ "vs UBM), " * .(k) ~ "joint predictions"), y = "Sample size per prediction (N)", title = ttl) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = "#334155", linewidth = 0.4),
                     panel.grid.minor = ggplot2::element_blank(), panel.grid.major.y = ggplot2::element_blank(),
                     plot.title = ggplot2::element_text(face = "bold", size = 10),
                     legend.position = if (one && multi) "bottom" else "none")
    right <- ggplot2::ggplot(d, ggplot2::aes(x = val, y = y)) +
      ggplot2::geom_path(ggplot2::aes(group = grp, colour = key), linewidth = 0.3, alpha = if (one) 0.8 else 1) +
      ggplot2::geom_point(ggplot2::aes(colour = key), size = 2.2, show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = pal) +
      ggplot2::scale_x_continuous(limits = c(-0.05, 1.05), breaks = c(0, 0.5, 1), labels = c("0", ".5", "1"), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(breaks = centers, labels = glab, limits = ylim, expand = c(0, 0), position = "right") +
      ggplot2::labs(x = show_lab, y = y_lab) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = "#334155", linewidth = 0.4),
                     panel.grid.minor = ggplot2::element_blank(), panel.grid.major.y = ggplot2::element_blank(),
                     axis.text.y.left = ggplot2::element_blank(), legend.position = "none")
    plots[[length(plots) + 1L]] <- patchwork::wrap_plots(left, right, nrow = 1, widths = c(4.4, 1))
    heights <- c(heights, max(d$y) + 3.2 + (if (one && multi) 1.2 else 0))
  }
  list(plot = patchwork::wrap_plots(plots, ncol = 1, heights = heights), height_in = sum(heights) * (if (one) 0.36 else 0.27) + 0.2)
}

# x-axis marks (log10 BF values) for the compressed axis: keep the marks apart and always include 0
viol_x_breaks <- function(raw_range, tx) {
  cand <- sort(unique(c(0, outer(c(-1, 1), c(1, 2, 5) %o% 10^(0:4)))))
  cand <- cand[cand >= raw_range[1] & cand <= raw_range[2]]
  pos <- tx(cand); gap <- 0.075 * diff(tx(raw_range))
  keep <- cand == 0
  for (i in order(abs(cand))) if (!keep[i] && all(abs(pos[i] - pos[keep]) >= gap)) keep[i] <- TRUE
  round(cand[keep])
}

viol_axis_labels <- function(v) parse(text = ifelse(v == 0, "1", paste0("10^{", as.integer(v), "}")))
viol_axis_breaks <- function(lims) {
  b <- pretty(lims, n = 6)
  b <- b[abs(b - round(b)) < 1e-9 & b >= lims[1L] & b <= lims[2L]]
  round(b)
}

globalVariables(c("px", "py", "val", "y", "q25", "q75", "median_log10", "n_f", "grp", "id", "key", "q25t", "q75t", "medt", "ymin_b", "ymax_b"))
