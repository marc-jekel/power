library(shiny)
library(bslib)
library(plotly)
library(shinycssloaders)
library(shinyjs)
library(DT)
library(parallel) 
library(ggplot2)
library(patchwork)
library(ggtext)
library(officer)
library(flextable)

paper_N <- c(20, 50, 100)

# Cross-platform parallel map. Uses fork-based mclapply on Unix/macOS and a
# PSOCK socket cluster on Windows. Returns a list of results (NULL on error).
# cl: an optional pre-built Windows cluster (see make_win_cluster below). When
# supplied, it is reused as-is instead of being created/destroyed on every call —
# important for callers that invoke par_lapply repeatedly in a loop (e.g. the
# sample-size bisection search), where per-call cluster spin-up/teardown would
# otherwise dominate the runtime.
par_lapply <- function(items, fn, n_cores, fns_to_export, cl = NULL) {
  if (.Platform$OS.type == "windows") {
    owns_cl <- is.null(cl)
    if (owns_cl) {
      # parent.frame() here is the *caller* of par_lapply (e.g. bf_par_map),
      # dynamically. All fns_to_export now live at the top level (see
      # compute_row_from_params below), so a plain .GlobalEnv lookup would
      # also work — parent.frame() is kept because inherits=TRUE lookup
      # from any caller frame within server() still reaches them fine, and
      # it's robust if a future worker fn is ever defined more locally.
      cl <- make_win_cluster(n_cores, fns_to_export, envir = parent.frame())
      on.exit(parallel::stopCluster(cl), add = TRUE)
    }
    tryCatch(
      parallel::parLapply(cl, items, fn),
      error = function(e) lapply(items, function(p) tryCatch(fn(p), error = function(e2) NULL))
    )
  } else {
    tryCatch(
      parallel::mclapply(items, fn, mc.cores = n_cores, mc.preschedule = FALSE),
      error = function(e) lapply(items, function(p) tryCatch(fn(p), error = function(e2) NULL))
    )
  }
}

# Builds a PSOCK cluster with the given functions exported and ready to use.
# Callers that invoke par_lapply repeatedly (e.g. inside a search loop) should
# build one cluster with this and pass it via par_lapply(..., cl = cl), then
# stopCluster() it once when done, rather than letting par_lapply create a
# fresh cluster on every call.
# envir defaults to the *caller's* frame (parent.frame()); see the note above
# par_lapply for why this is safe even though the exported functions are now
# all top-level.
make_win_cluster <- function(n_cores, fns_to_export, envir = parent.frame()) {
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterExport(cl, varlist = fns_to_export, envir = envir)
  parallel::clusterEvalQ(cl, {
    library(shiny)
  })
  cl
}

fmt <- function(x, digits = 5,
                small_cutoff = 0.001,
                large_cutoff = 1e4) {

  if (length(x) == 0 || is.na(x) || !is.finite(x)) return("—")

  ax <- abs(x)
  prefix <- if (x < 0) "-" else ""

  sci <- function(val) {
    s     <- formatC(val, format = "e", digits = 2)
    parts <- strsplit(s, "e")[[1]]
    mant  <- as.numeric(parts[1])
    exp   <- as.integer(parts[2])
    if (abs(mant) == 1) paste0(prefix, "10^", exp)
    else                paste0(prefix, signif(mant, 3), " × 10^", exp)
  }

  if (ax > 0 && ax < small_cutoff) return(sci(ax))
  if (ax >= large_cutoff)           return(sci(ax))

  formatC(x, format = "f", digits = digits, drop0trailing = TRUE)
}

fmt_html <- function(...) {
  HTML(gsub("10\\^(-?[0-9]+)", "10<sup>\\1</sup>", fmt(...)))
}

# Bayes factors in the summary tables: four significant digits (1578.4, 0.2773) instead of five decimals.
fmt_bf <- function(x) {
  if (length(x) == 0 || is.na(x) || !is.finite(x)) return("—")
  if (abs(x) >= 1e4 || (abs(x) > 0 && abs(x) < 0.001)) return(fmt(x))
  formatC(signif(x, 4), format = "fg", digits = 4, flag = "#", drop0trailing = TRUE)
}
fmt_bf_html <- function(x) HTML(gsub("10\\^(-?[0-9]+)", "10<sup>\\1</sup>", fmt_bf(x)))

default_N_value <- function(r) {
  if (r <= length(paper_N)) {
    paper_N[r]
  } else {
    paper_N[length(paper_N)] + (r - length(paper_N)) * 20
  }
}

clamp01 <- function(x) max(0, min(1, x))
clamp11 <- function(x) max(-1, min(1, x))

# Format a small positive number as 10^n or a×10^n (uses formatC to avoid log10 fp errors)
nf_fmt_sep <- function(x) {
  if (x <= 0) return("0")
  if (x >= 0.001) return(as.character(signif(x, 3)))
  s    <- formatC(x, format = "e", digits = 2)          # e.g. "1.00e-06"
  parts <- strsplit(s, "e")[[1]]
  mant  <- as.numeric(parts[1])
  exp   <- as.integer(parts[2])
  if (abs(mant) == 1) paste0("10^", exp) else paste0(signif(mant, 3), "×10^", exp)
}
# Format H₁ ref: if the sep would be lost in 4-sig-fig rounding, show "base±sep"
nf_fmt_ref <- function(h1_ref, h0_ref = 0) {
  if (is.na(h1_ref) || !is.finite(h1_ref)) return("—")
  sep      <- h1_ref - h0_ref
  abs_sep  <- abs(sep)
  sep_sign <- if (sep >= 0) "+" else "−"
  # Show compound form when sep would be lost in rounding, or when the reference
  # is 0 (so the derived value looks like a raw tiny number instead of "0±sep")
  use_compound <- abs_sep > 0 && (
    isTRUE(signif(h1_ref, 4) == signif(h0_ref, 4)) ||
    h0_ref == 0
  )
  if (use_compound) {
    return(paste0(as.character(signif(h0_ref, 4)), sep_sign, nf_fmt_sep(abs_sep)))
  }
  if (h1_ref == 0) return("0")
  abs_x <- abs(h1_ref)
  if (abs_x >= 0.001 && abs_x < 10000) return(as.character(signif(h1_ref, 4)))
  exp  <- floor(log10(abs_x))
  mant <- signif(h1_ref / 10^exp, 3)
  if (abs(mant) == 1) return(paste0(if (mant < 0) "−" else "", "10^", exp))
  paste0(mant, "×10^", exp)
}

opposite_relation <- function(rel) {
  if (identical(rel, "≤")) return("≥")
  if (identical(rel, "≥")) return("≤")
  "≥"
}

# Like %||% but also replaces NA and non-finite values with a default.
safe_num <- function(x, default) {
  if (is.null(x) || length(x) != 1L || is.na(x) || !is.finite(x)) default else x
}

# Visually-hidden <label>, for inputs whose meaning is conveyed sightedly by
# surrounding table layout (row/column headers) but would otherwise have no
# accessible name at all for screen reader users.
# Header box used at the top of every tab (same look as the result header).
info_tip <- function(text)
  tags$span(class = "info-tip", tabindex = "0", `data-tip` = text, `aria-label` = text, icon("circle-info"))
tab_header <- function(title, subtitle)
  div(class = "dashboard-shell",
    div(class = "dashboard-header",
      div(class = "dashboard-title", title, info_tip(subtitle))))

sr_label <- function(for_id, text) tags$label(class = "sr-only", `for` = for_id, text)

# Combine the powers of the first k tests (independent data per prediction):
# "all": all tests significant (conjunction) = product of the powers;
# "any": at least one test significant (disjunction) = 1 - product of the miss probabilities.
combine_powers <- function(powers, rule = "all") {
  if (identical(rule, "any")) 1 - prod(1 - powers) else prod(powers)
}

shift_ref_by_wiggle <- function(ref, relation, offset) {
  if (identical(relation, "≤")) return(clamp11(ref - offset))
  if (identical(relation, "≥")) return(clamp11(ref + offset))
  clamp11(ref)
}

# Prior probability of H_a under independent Uniform(0,1) priors on θ_c, θ_t.
# H_a: θ_t − θ_c {rel} h1_ref. Exact formula for the unit-square uniform.
ha_prior_vol_two_group <- function(h1_ref, rel) {
  if (is.na(h1_ref)) return(NA_real_)
  if (identical(rel, "≥")) {
    if (h1_ref >= 0) (1 - h1_ref)^2 / 2       # area above diagonal, ref >= 0
    else             1 - h1_ref^2 / 2           # area above diagonal, ref < 0
  } else {
    if (h1_ref <= 0) (1 + h1_ref)^2 / 2        # area below diagonal, ref <= 0
    else             1 - (1 - h1_ref)^2 / 2    # area below diagonal, ref > 0
  }
}

make_wiggle_hint <- function(relation, offset) {
  op_symbol <- if (identical(relation, "≥")) "+" else "−"
  div(class = "wiggle-pill",
      title = "Minimum required separation between H_A and H_0 (set in sidebar)",
      HTML(paste0("H₀ = H<sub>A</sub> ", op_symbol, " ", fmt(offset))))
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
# length(kc_vec) x length(ke_vec) matrix. relation "≥": d >= cutoff; "≤": d <= cutoff.
bf_two_group_matrix <- function(kc_vec, ke_vec, n, cutoff, relation,
                                G = max(2048L, 32L * ceiling(sqrt(n)))) {
  ge <- identical(relation, "≥")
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

# Single-pair BF with potentially unequal group sizes (nc ≠ ne).
# Same quadrature approach as bf_two_group_matrix but accepts separate nc, ne.
bf_two_group_single <- function(kc, ke, nc, ne, cutoff, relation,
                                G = max(4096L, 64L * ceiling(sqrt(max(nc, ne))))) {
  ge <- identical(relation, "≥")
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

# ---- Convolution machinery (identical to the one-group app) ----------------
atom_mean <- function(value, w) {
  ok <- is.finite(value)
  if (!any(ok)) return(NA_real_)
  sum(value[ok] * w[ok]) / sum(w[ok])
}

# Linear convolution via FFT, padded to a 5-smooth length so the transform
# stays fast (stats::convolve pads to nx+ny-1, which can hit a large prime).
fft_convolve <- function(a, b) {
  n  <- length(a) + length(b) - 1L
  nf <- nextn(n, c(2L, 3L, 5L))
  r  <- Re(fft(fft(c(a, numeric(nf - length(a)))) *
              fft(c(b, numeric(nf - length(b)))), inverse = TRUE)) / nf
  r[seq_len(n)]
}

# Cumulative convolution of per-prediction log-BF distributions.
bf_conv_cumulative <- function(values, weights, h = 0.01) {
  K <- length(values)
  out <- vector("list", K)

  to_dense <- function(v, wt) {
    if (length(v) == 0) return(list(off = 0L, pmf = 1))
    keep <- wt >= 1e-12 * sum(wt)
    v <- v[keep]; wt <- wt[keep]
    idx <- round(v / h)
    off <- min(idx)
    pmf <- numeric(max(idx) - off + 1L)
    ag  <- tapply(wt / sum(wt), idx - off + 1L, sum)
    pmf[as.integer(names(ag))] <- as.numeric(ag)
    list(off = off, pmf = pmf)
  }

  cur <- to_dense(values[[1]], weights[[1]])
  out[[1]] <- list(off = cur$off, pmf = cur$pmf, h = h)

  if (K >= 2) {
    for (c in 2:K) {
      nxt <- to_dense(values[[c]], weights[[c]])
      cur <- list(
        off = cur$off + nxt$off,
        pmf = pmax(fft_convolve(cur$pmf, nxt$pmf), 0)
      )
      out[[c]] <- list(off = cur$off, pmf = cur$pmf, h = h)
    }
  }
  out
}

conv_values <- function(d) (d$off + seq_along(d$pmf) - 1L) * d$h
conv_prop_above <- function(d, log_thr) {
  s <- sum(d$pmf)
  if (s <= 0) return(NA_real_)
  sum(d$pmf[conv_values(d) > log_thr]) / s
}
conv_weighted_median <- function(d) {
  v <- conv_values(d)
  o <- order(v)
  cs <- cumsum(d$pmf[o]) / sum(d$pmf)
  v[o][which(cs >= 0.5)[1]]
}
conv_sample <- function(d, n_draw) {
  pmf <- pmax(d$pmf, 0)
  if (n_draw <= 0 || sum(pmf) <= 0) return(numeric(0))
  idx <- sample.int(length(pmf), size = n_draw, replace = TRUE, prob = pmf / sum(pmf))
  (d$off + idx - 1L) * d$h + runif(n_draw, -d$h / 2, d$h / 2)
}

make_bf_summary_table <- function(mean_bf_h0, mean_bf_ha, mean_bf_ratio,
                                  median_bf_h0, median_bf_ha, median_bf_ratio,
                                  joint = FALSE) {
  lbl_h0  <- if (joint) "BF(jH<sub>0</sub> vs UBM)" else "BF(H<sub>0</sub> vs UBM)"
  lbl_ha  <- if (joint) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)"
  lbl_rat <- if (joint) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)"
  tags$table(
    class = "bf-summary-table",
    tags$thead(
      tags$tr(
        tags$th("Bayes factors"),
        tags$th("Mean"),
        tags$th("Median")
      )
    ),
    tags$tbody(
      tags$tr(
        tags$td(HTML(lbl_h0)),
        tags$td(fmt_bf_html(mean_bf_h0)),
        tags$td(fmt_bf_html(median_bf_h0))
      ),
      tags$tr(
        tags$td(tags$strong(HTML(lbl_ha))),
        tags$td(tags$strong(fmt_bf_html(mean_bf_ha))),
        tags$td(tags$strong(fmt_bf_html(median_bf_ha)))
      ),
      tags$tr(
        tags$td(HTML(lbl_rat)),
        tags$td(fmt_bf_html(mean_bf_ratio)),
        tags$td(fmt_bf_html(median_bf_ratio))
      )
    )
  )
}

metric_tile <- function(label, value, accent = "neutral") {
  div(
    class = paste("metric-tile", paste0("accent-", accent)),
    div(class = "metric-label", HTML(label)),
    div(class = "metric-value", value)
  )
}

card_header_text <- function(n) {
  w <- c("One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten", "Eleven", "Twelve")
  if (n == 1) "One Prediction" else paste(if (n <= 12) w[n] else n, "Joint Predictions")
}

# step between the labels on an axis "predictions 1 to k": at most 15 labels, round numbers
k_tick_step <- function(n) { s <- c(1, 2, 5, 10, 20, 25, 50, 100, 200, 500, 1000); s[which(n / s <= 15)[1]] }

# Many result cards: write each card's HTML directly and resolve the shared dependencies only once. Resolving them
# again for every one of e.g. 90 cards took most of the time needed to build a row. The HTML is the same.
cards_html <- function(cards) {
  deps <- htmltools::resolveDependencies(htmltools::findDependencies(cards[seq_len(min(2L, length(cards)))]), resolvePackageDir = FALSE)
  html <- paste(vapply(cards, function(x) as.character(htmltools::doRenderTags(x)), character(1)), collapse = "")
  htmltools::attachDependencies(htmltools::HTML(html), deps)
}

make_card <- function(id_prefix, title,
                      p_ctrl_value, p_exp_value,
                      h1_relation, h1_ref,
                      offset = 0.0000000001,
                      power_value = NA_real_,
                      freq_label = "Conventional power",
                      mean_bf_h0 = NA_real_,
                      mean_bf_ha = NA_real_,
                      mean_bf_ratio = NA_real_,
                      median_bf_h0 = NA_real_,
                      median_bf_ha = NA_real_,
                      median_bf_ratio = NA_real_,
                      comp_mean_bf_h0 = NA_real_, comp_mean_bf_ha = NA_real_, comp_mean_bf_ratio = NA_real_,
                      comp_median_bf_h0 = NA_real_, comp_median_bf_ha = NA_real_, comp_median_bf_ratio = NA_real_,
                      prop_above_threshold = NA_real_,
                      prop_above_threshold_ratio = NA_real_,
                      pa_bf_type = "ha_vs_ubm",
                      n_conditions = 1,
                      bf_threshold = 10) {
  
  # H₀ shares the same reference θ₀ as the H<sub>A</sub> input; H<sub>A</sub> = θ₀+ε in computation
  h0_relation <- if (identical(h1_relation, "≥")) "≤" else "≥"
  h0_ref      <- h1_ref   # H₀: θ ≤ θ₀  (same reference value as entered)
  card(
    class = "scenario-card",
    div(class = "card-top-accent"),
    card_header(
      class = "scenario-card-header",
      div(class = "scenario-card-title", card_header_text(n_conditions))
    ),
    
    div(
      class = "metric-grid",
      metric_tile(freq_label, fmt(power_value), "blue"),
      metric_tile(
        if (identical(pa_bf_type, "ha_vs_h0")) {
          if (n_conditions == 1) paste0("Probability BF(H<sub>A</sub> vs H<sub>0</sub>) > ", fmt(bf_threshold))
          else                   paste0("Probability BF(jH<sub>A</sub> vs jH<sub>0</sub>) > ", fmt(bf_threshold), "<br><span style='font-weight:400;'>(Predictions 1 to ", n_conditions, ")</span>")
        } else {
          if (n_conditions == 1) paste0("Probability BF(H<sub>A</sub> vs UBM) > ", fmt(bf_threshold))
          else                   paste0("Probability BF(jH<sub>A</sub> vs UBM) > ", fmt(bf_threshold), "<br><span style='font-weight:400;'>(Predictions 1 to ", n_conditions, ")</span>")
        },
        fmt(if (identical(pa_bf_type, "ha_vs_h0")) prop_above_threshold_ratio else prop_above_threshold),
        "green"
      )
    ),
    
    div(
      class = "card-section card-table-section",
      div(class = "card-section-title",
          if (n_conditions > 1) "Joint Bayes factors" else "Bayes factors"),
      make_bf_summary_table(
        mean_bf_h0 = mean_bf_h0,
        mean_bf_ha = mean_bf_ha,
        mean_bf_ratio = mean_bf_ratio,
        median_bf_h0 = median_bf_h0,
        median_bf_ha = median_bf_ha,
        median_bf_ratio = median_bf_ratio,
        joint = n_conditions > 1
      )
    ),

    div(class = "card-button-row card-button-row-one", actionButton(
        inputId = paste0(id_prefix, "_show_hist"),
        label = tagList(icon("chart-column"), " Show BF distribution"),
        class = "btn btn-outline-secondary btn-sm card-btn"
      )),

    if (n_conditions > 1) tags$details(
      class = "card-single-group",
      tags$summary(class = "card-single-title", "Single prediction (not joint)"),
    div(
        class = "card-hyp-badge",
        tags$span(style = "white-space:nowrap; font-weight:700; color:#0f1f1c;", title),     # the single prediction this card adds
        tags$span(class = "card-hyp-sep", "|"),
        tags$span(style = "white-space:nowrap;",
          tags$span(class = "card-hyp-label", "Assumed"),
          tags$span(class = "card-hyp-val", paste0(" θ_t=", fmt(p_exp_value), " | θ_c=", fmt(p_ctrl_value)))
        ),
        tags$span(class = "card-hyp-sep", "|"),
        tags$span(style = "white-space:nowrap;",
          tags$span(class = "card-hyp-label", HTML("H<sub>A</sub>")),
          tags$span(class = "card-hyp-val", paste0(" θ_t − θ_c ", h1_relation, " ", nf_fmt_ref(shift_ref_by_wiggle(h1_ref, h1_relation, offset), h0_ref)))
        ),
        tags$span(class = "card-hyp-sep", "|"),
        tags$span(style = "white-space:nowrap;",
          tags$span(class = "card-hyp-label", "H₀"),
          tags$span(class = "card-hyp-val", paste0(" θ_t − θ_c ", h0_relation, " ", nf_fmt_ref(h0_ref, h1_ref)))
        )
      ),
      div(
          class = "card-section card-table-section",
          div(class = "card-section-title", "Bayes factors"),
          make_bf_summary_table(
            mean_bf_h0 = comp_mean_bf_h0,
            mean_bf_ha = comp_mean_bf_ha,
            mean_bf_ratio = comp_mean_bf_ratio,
            median_bf_h0 = comp_median_bf_h0,
            median_bf_ha = comp_median_bf_ha,
            median_bf_ratio = comp_median_bf_ratio,
            joint = FALSE
          )
        ),
      div(class = "card-button-row card-button-row-one", actionButton(
        inputId = paste0(id_prefix, "_show_atoms"),
        label = tagList(icon("table"), " Show outcome table"),
        class = "btn btn-outline-secondary btn-sm card-btn"
      ))
    ) else tags$details(class = "card-single-group", style = "visibility:hidden;", tags$summary(class = "card-single-title", "Single prediction (not joint)"))
  )
}

share_css <- r"---(
.pw-qr-overlay { position: fixed; inset: 0; z-index: 10500; display: flex; align-items: center; justify-content: center; background: rgba(15, 20, 35, .55); }
.pw-qr-card { background: #fff; color: #1f2430; border-radius: 14px; padding: 22px 24px 18px; box-shadow: 0 18px 60px rgba(0,0,0,.35); display: flex; flex-direction: column; align-items: center; gap: 12px; max-width: 92vw; }
.pw-qr-svg svg { width: min(70vmin, 420px); height: auto; display: block; }
.pw-qr-note { font-size: 12px; color: #475569; text-align: center; max-width: 360px; }
.pw-qr-link { font-size: 12px; color: #1a5fb4; word-break: break-all; max-width: 380px; text-align: center; }
.pw-qr-wait { flex-direction: row; align-items: center; gap: 12px; padding: 18px 24px; font-size: 14px; color: #334155; }
.pw-qr-spin { width: 18px; height: 18px; border: 2px solid #cbd5e1; border-top-color: #0b5c55; border-radius: 50%; animation: pwqrspin 0.8s linear infinite; }
@keyframes pwqrspin { to { transform: rotate(360deg); } }
.pw-qr-btns { display: flex; gap: 8px; flex-wrap: wrap; justify-content: center; }
.pw-qr-btns button { font: inherit; font-size: 13px; padding: 6px 12px; border-radius: 8px; border: 1px solid #cbd5e1; background: #f1f5f9; color: #1f2430; cursor: pointer; }
.pw-qr-btns button:hover { background: #e2e8f0; }
.pw-toast { position: fixed; bottom: 28px; left: 50%; transform: translateX(-50%); z-index: 10600; padding: 8px 16px; border-radius: 8px; background: #0f1f1c; color: #fff; font-size: 13px; transition: opacity .4s; }
.pw-toast.pw-toast-out { opacity: 0; }
.vi-grid { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 2px 14px; margin: 4px 0 6px; }
.vi-grid .form-group { margin-bottom: 6px; }
.vi-grid label.control-label { font-size: 12.5px; font-weight: 600; color: #334155; min-height: 1.5em; display: block; line-height: 1.25; margin-bottom: 3px; }
.vi-grid .form-control { font-size: 13px; padding: 4px 8px; height: 32px; }
.vi-help { font-size: 12px; color: #475569; margin: 2px 0 8px; max-width: 900px; }
.vi-busy { display: none; align-items: center; gap: 10px; margin: 6px 0; padding: 8px 12px; border-radius: 6px; background: #eff6ff; color: #1e3a8a; font-size: 13px; border: 1px solid #bfdbfe; }
.vi-busy.on { display: flex; }
.vi-spin { width: 16px; height: 16px; border: 2px solid #bfdbfe; border-top-color: #1e3a8a; border-radius: 50%; animation: vispin 0.8s linear infinite; }
@keyframes vispin { to { transform: rotate(360deg); } }
#vi_plotly { position: relative; min-height: 60px; }
#vi_plotly.recalculating > * { opacity: 0.3; transition: opacity 0.2s; }
#vi_plotly.recalculating { opacity: 1 !important; }

.vi-actions .shiny-input-container { margin-bottom: 0; }
.vi-actions .form-group { margin-bottom: 0; }
.vi-display .form-group { margin-bottom: 4px; }
.vi-display label.control-label { min-height: 0; }
.vi-options { display: flex; flex-wrap: wrap; gap: 2px 26px; margin: 0 0 10px; }
.vi-opt { display: flex; align-items: center; gap: 8px; }
.vi-opt .form-group, .vi-opt .shiny-input-container { margin-bottom: 0; }
.vi-opt-label { font-size: 11.5px; font-weight: 700; color: #475569; }
.vi-actions { display: flex; flex-wrap: wrap; gap: 8px; align-items: center; margin: 2px 0 10px; }
.vi-actions .btn { margin: 0; }
.vi-actions .shiny-input-container, .vi-actions .form-group { margin-bottom: 0; }
.vi-actions .selectize-input { min-height: 30px; padding: 4px 8px; font-size: 12.5px; }
@media (max-width: 900px) { .vi-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); } }

.pw-share-hidden { position: absolute; width: 1px; height: 1px; overflow: hidden; opacity: 0; pointer-events: none; }
)---"

share_js <- r"---(
(function() {
  function toast(msg) {
    var t = document.createElement('div');
    t.className = 'pw-toast'; t.setAttribute('role', 'status'); t.textContent = msg;
    document.body.appendChild(t);
    setTimeout(function() { t.classList.add('pw-toast-out'); }, 2200);
    setTimeout(function() { t.remove(); }, 2700);
  }
  function copyText(text) {
    if (navigator.clipboard && window.isSecureContext) return navigator.clipboard.writeText(text);
    return new Promise(function(res, rej) {
      var ta = document.createElement('textarea');
      ta.value = text; ta.style.position = 'fixed'; ta.style.opacity = '0';
      document.body.appendChild(ta); ta.select();
      var ok = false; try { ok = document.execCommand('copy'); } catch (e) {}
      ta.remove(); ok ? res() : rej();
    });
  }
  function closeQr() { var q = document.getElementById('pw-qr-overlay'); if (q) q.remove(); }
  // immediate feedback while the server builds the link and the QR code
  document.addEventListener('click', function(e) {
    if (!(e.target.closest && e.target.closest('#share_open'))) return;
    closeQr();
    var o = document.createElement('div'); o.id = 'pw-qr-overlay'; o.className = 'pw-qr-overlay';
    var card = document.createElement('div'); card.className = 'pw-qr-card pw-qr-wait';
    var sp = document.createElement('div'); sp.className = 'pw-qr-spin';
    var tx = document.createElement('div'); tx.textContent = 'Creating link and QR code \u2026';
    card.appendChild(sp); card.appendChild(tx); o.appendChild(card); document.body.appendChild(o);
    o.addEventListener('click', function(ev) { if (ev.target === o) closeQr(); });
    setTimeout(function() { var w = document.querySelector('.pw-qr-wait'); if (w) { closeQr(); toast('The link took too long. Please try again.'); } }, 40000);
  }, true);
  // QR code of the share link in the middle of the screen
  Shiny.addCustomMessageHandler('pw_qr', function(m) {
    closeQr();
    if (m.fail) return;
    var o = document.createElement('div'); o.id = 'pw-qr-overlay'; o.className = 'pw-qr-overlay';
    var card = document.createElement('div'); card.className = 'pw-qr-card'; card.setAttribute('role', 'dialog');
    card.setAttribute('aria-label', 'Share link and QR code');
    if (m.svg) { var sv = document.createElement('div'); sv.className = 'pw-qr-svg'; sv.innerHTML = m.svg; card.appendChild(sv); }
    var nt = document.createElement('div'); nt.className = 'pw-qr-note';
    nt.textContent = m.svg ? 'Opens this app with all your input (settings, predictions, sample sizes). Results are computed again when the link is opened.'
                           : 'This input is too large for a QR code. Use the link instead.';
    card.appendChild(nt);
    var lk = document.createElement('div'); lk.className = 'pw-qr-link'; lk.textContent = m.url.length > 140 ? m.url.slice(0, 120) + ' ...' : m.url; card.appendChild(lk);
    var bt = document.createElement('div'); bt.className = 'pw-qr-btns';
    var items = [['copy', 'Copy link']]; if (m.svg) items.push(['pdf', 'Download PDF']); items.push(['close', 'Close']);
    items.forEach(function(x) { var b = document.createElement('button'); b.type = 'button'; b.setAttribute('data-k', x[0]); b.textContent = x[1]; bt.appendChild(b); });
    card.appendChild(bt); o.appendChild(card);
    o.addEventListener('click', function(e) {
      var t = e.target, k = t.getAttribute ? t.getAttribute('data-k') : null;
      if (k === 'copy') { copyText(m.url).then(function() { toast('Link copied to the clipboard'); }).catch(function() { window.prompt('Copy this link:', m.url); }); }
      else if (k === 'pdf') { toast('Building PDF \u2026'); var a = document.getElementById('qr_pdf'); if (a) a.click(); }
      else if (k === 'close' || t === o) closeQr();
    });
    document.body.appendChild(o);
  });
  document.addEventListener('keydown', function(e) { if (e.key === 'Escape') closeQr(); });
  // opening a link with #s=... restores that input once the app is up
  function banner(on) {
    var old = document.getElementById('pw-share-loading'); if (old) old.remove();
    if (!on) return;
    var d = document.createElement('div'); d.id = 'pw-share-loading'; d.setAttribute('role', 'status');
    d.style.cssText = 'position:fixed; top:14px; left:50%; transform:translateX(-50%); z-index:100000; padding:8px 16px; border-radius:10px; background:#0b5c55; color:#fff; font-size:13px; box-shadow:0 4px 14px rgba(0,0,0,.25);';
    d.textContent = 'Loading the shared input ...';
    document.body.appendChild(d);
    setTimeout(function() { banner(false); }, 60000);
  }
  Shiny.addCustomMessageHandler('pw_share_done', function(msg) { banner(false); });
  window.addEventListener('hashchange', function() { if (/^#s=[A-Za-z0-9_-]+$/.test(location.hash || '')) location.reload(); });
  $(document).one('shiny:connected', function() {
    var m = /^#s=([A-Za-z0-9_-]+)$/.exec(location.hash || '');
    if (!m) return;
    banner(true);
    $(document).one('shiny:idle', function() {
      setTimeout(function() {
        Shiny.setInputValue('share_payload', m[1], { priority: 'event' });
        try { history.replaceState(null, '', location.pathname + location.search); } catch (e) {}
      }, 300);
    });
  });
})();
)---"

ui <- page_sidebar(
  title = NULL,
  
  sidebar = sidebar(

    uiOutput("all_warnings_ui"),
    conditionalPanel(
      condition = "input.main_tabs !== 'violations'",
      numericInput("n_cols", "Number of predictions (k)", value = 3, min = 1, max = 30)
    ),

    conditionalPanel(
      condition = "input.main_tabs === 'hypotheses'",
      div(class = "sidebar-divider"),
      div(class = "sidebar-section-title", "Set all"),
      numericInput("set_all_p_ctrl", "Control (θ_c)", value = 0.5, min = 0, max = 1, step = 0.01),
      numericInput("set_all_p_exp",  "Treatment (θ_t)", value = 0.6, min = 0, max = 1, step = 0.01),
      div(style = "display:flex; gap:8px; align-items:flex-end;",
        div(style = "flex:1;",
          selectInput("set_all_h1_relation", HTML("H<sub>A</sub> ineq."), choices = c("≤", "≥"), selected = "≥")),
        div(style = "flex:2;",
          numericInput("set_all_h1_ref", HTML("H<sub>A</sub> ref. (θ<sub>t</sub> − θ<sub>c</sub>)"), value = 0, min = -1, max = 1, step = 0.000001))
      ),
      numericInput("h1_wiggle", HTML("Minimum separation ε between H<sub>A</sub> and H<sub>0</sub>"),
                   value = 0.0000000001, min = 0, max = 1, step = 0.0000000001)
    ),

    conditionalPanel(
      condition = "input.main_tabs === 'power_analysis' || input.main_tabs === 'sample_size' || input.main_tabs === 'violations'",
      div(class = "sidebar-divider"),
      div(class = "sidebar-section-title", "Inference"),
      div(style = "display:flex; gap:8px; align-items:flex-end;",
        div(style = "flex:1;",
          numericInput("bf_threshold", "BF evidence threshold τ", value = 10, min = 0.000001, step = 0.1)
        ),
        div(style = "flex:1;",
          numericInput("alpha", "Type I error rate (α)", value = 0.05, min = 0.000001, max = 1, step = 0.001)
        )
      ),
      radioButtons("conv_rule", "Conventional test:",
        choiceNames  = list(
          tags$span("All tests significant (conjunction)", style = "font-size:13px;"),
          tags$span("At least one test significant (disjunction)", style = "font-size:13px;")
        ),
        choiceValues = list("all", "any"), selected = "all"),

      div(class = "sidebar-divider")
    ),

    conditionalPanel(
      condition = "input.main_tabs !== 'hypotheses'",
      tags$details(class = "sidebar-more",
        tags$summary("More options"),
        conditionalPanel(condition = "input.main_tabs === 'power_analysis' || input.main_tabs === 'sample_size' || input.main_tabs === 'violations'",
          checkboxInput("use_bonferroni", "Bonferroni correction", value = FALSE),
          conditionalPanel(condition = "input.main_tabs !== 'violations'", uiOutput("nf_ha_vol_ui"))
        ),
    conditionalPanel(
      condition = "input.main_tabs === 'power_analysis' || input.main_tabs === 'sample_size' || input.main_tabs === 'violations'",
      div(class = "sidebar-section-title", "Advanced"),
      conditionalPanel(
        condition = "input.main_tabs !== 'violations'",
        checkboxInput("use_parallel", tagList(icon("microchip"), " Parallelization (multi-core) ", info_tip("Uses several CPU cores: across scenarios on the Power tab (helps most with 8+ scenarios), in the search on the Sample size tab (helps most with many predictions). With few scenarios the startup overhead may exceed the benefit. Disable on servers where forking is not supported.")), value = FALSE)
      ),
      selectInput(
        "w_tol_exp",
        tagList("Outcome precision ", info_tip("Controls how many outcome combinations are evaluated.")),
        choices = c(
          "1e-4  — fast (~99.99% mass)"  = "-4",
          "1e-6  — balanced"             = "-6",
          "1e-8  — thorough"             = "-8",
          "1e-10 — very thorough"        = "-10",
          "1e-12 — near-exact (default)" = "-12"
        ),
        selected = "-12"
      ),
      selectInput(
        "conv_h",
        tagList("Convolution bin size (h) ", info_tip("Bin width for discretising log-BF distributions before convolution.")),
        choices = c(
          "0.05 - fast, coarse"  = "0.05",
          "0.02 - balanced"      = "0.02",
          "0.01 - default"       = "0.01",
          "0.005 - fine"         = "0.005",
          "0.002 - very fine"    = "0.002"
        ),
        selected = "0.01"
      )
    ),

    # ── Quadrature (power, sample size, data analysis) ──────────
    conditionalPanel(
      condition = "input.main_tabs !== 'hypotheses'",
      div(class = "sidebar-divider"),
      div(class = "sidebar-section-title", "Quadrature"),
      selectInput(
        "quad_G",
        tagList("Quadrature grid size (G) ", info_tip("Number of integration points used to evaluate P(θ_t > θ_c + ε | data). With auto, G = max(2048, 32×√n) adapts to sample size. Larger G reduces integration error but increases computation time.")),
        choices = c(
          "512  — fast, coarse"   = "512",
          "1024 — balanced"       = "1024",
          "2048 — default (auto)" = "auto",
          "4096 — fine"           = "4096",
          "8192 — very fine"      = "8192"
        ),
        selected = "auto"
      ),
      div(class = "sidebar-divider")
    )
      )
    ),

    conditionalPanel(
      condition = "input.main_tabs === 'hypotheses'",
      div(class = "sidebar-divider")
    ),
    div(class = "sidebar-section-title", "Session"),
    div(class = "session-btn-group",
      downloadButton("save_session", "Save", class = "btn-session-save", title = "Save session (.rds)"),
      actionButton("share_open", tagList(icon("share-nodes"), " Share"), class = "btn-session-save", title = "Share link / QR code"),
      tags$span(class = "pw-share-hidden", downloadLink("qr_pdf", "")),
      div(class = "session-restore-wrap",
        fileInput("restore_session", NULL, accept = ".rds", width = "100%",
                  buttonLabel = tagList(icon("upload"), " Restore"),
                  placeholder = ""))),

    div(class = "sidebar-footer",
      tags$a(href = "https://modeling-for-everyone.eu/posts/bf_power/#whats-new", target = "_blank", rel = "noopener",
             class = "app-version", title = "What's new", "v0.1 (beta) \u00b7 what's new"),
      tags$a(href = "mailto:mjekel@uni-koeln.de?subject=Feedback: Two-Group Binomial App",
             class = "app-feedback-link", "Feedback"),
      tags$a(href = "https://github.com/marc-jekel/power", target = "_blank",
             class = "app-feedback-link", icon("github")))

  ),

  useShinyjs(),
  
  tags$head(
    tags$style(HTML(share_css)),
    tags$script(HTML(share_js)),
    # feedback for every waiting phase: a small "Working" pill whenever the server is busy for more than half a second,
    # and "Preparing the file" for downloads (which Shiny itself does not report)
    tags$script(HTML(r"---(
(function () {
  var pill = null, t0 = 0, showT = null, tick = null, files = 0, busy = false;
  function draw() {
    if (!pill) { pill = document.createElement('div'); pill.id = 'wait-pill'; pill.setAttribute('role', 'status'); pill.innerHTML = '<span class="wp-spin"></span><span class="wp-t"></span>'; document.body.appendChild(pill); }
    var s = Math.round((Date.now() - t0) / 1000);
    pill.querySelector('.wp-t').textContent = (files ? 'Preparing the file …' : 'Working …') + (s >= 2 ? ' ' + s + ' s' : '');
    pill.classList.add('on');
  }
  function start(delay) { if (showT || tick) return; t0 = Date.now(); showT = setTimeout(function () { showT = null; draw(); tick = setInterval(draw, 500); }, delay); }
  function stop() { if (busy || files) return; clearTimeout(showT); clearInterval(tick); showT = tick = null; if (pill) pill.classList.remove('on'); }
  $(document).on('shiny:busy', function () { busy = true; start(500); });
  // two frames after "idle", so that the pill stays until the browser has drawn the new content
  $(document).on('shiny:idle', function () { busy = false; requestAnimationFrame(function () { requestAnimationFrame(function () { setTimeout(stop, 150); }); }); });
  document.addEventListener('click', function (e) {
    var a = e.target.closest && e.target.closest('a.shiny-download-link');
    if (!a || a.id === 'qr_pdf') return;
    var url = a.getAttribute('href');
    if (!url) return;
    e.preventDefault(); e.stopImmediatePropagation();
    if (a.classList.contains('bw-busy')) return;
    a.classList.add('bw-busy'); files++; clearTimeout(showT); clearInterval(tick); showT = tick = null; start(0);
    var name = 'download';
    fetch(url).then(function (r) {
      if (!r.ok) throw new Error(r.status);
      var m = /filename="?([^";]+)"?/.exec(r.headers.get('content-disposition') || ''); if (m) name = m[1];
      return r.blob();
    }).then(function (blob) {
      var x = document.createElement('a'); x.href = URL.createObjectURL(blob); x.download = name; document.body.appendChild(x); x.click(); x.remove();
      setTimeout(function () { URL.revokeObjectURL(x.href); }, 60000);
    }).catch(function () { alert('The file could not be created. Please try again.'); })
      .then(function () { a.classList.remove('bw-busy'); files--; stop(); });
  }, true);
})();
)---")),
    # embedded in the website: the page reports how much of the app window is below the bottom of the screen,
    # and the floating buttons move up by that amount
    tags$script(HTML("window.addEventListener('message', function(e) { if (e.source !== window.parent || !e.data || e.data.type !== 'manypred-viewport') return; var h = Math.max(0, Math.min(Number(e.data.hidden) || 0, window.innerHeight - 110)); document.documentElement.style.setProperty('--dock-hidden', h + 'px'); var top = Math.max(0, Math.min(Number(e.data.above) || 0, window.innerHeight)); document.documentElement.style.setProperty('--mid-y', Math.max(70, (top + window.innerHeight - h) / 2) + 'px'); });")),
    # the mouse wheel (or a slight touch on a Magic Mouse) must not change number fields
    tags$script(HTML("document.addEventListener('wheel', function(e) { var t = e.target; if (t && t.type === 'number' && t === document.activeElement) e.preventDefault(); }, { passive: false });")),
    tags$script(HTML("(function(){ var t0=0, on=false, stage='', timer=null, el=null;
function txt(){ var s=Math.round((Date.now()-t0)/1000); var kk=$('#n_cols').val(), rr=$('#n_rows').val(); var info=''; if(on==='simulate_data') info='k = '+kk+', '+rr+' scenario'+(rr==1?'':'s'); else if(on==='nf_run') info='k = '+kk; return {t: stage==='render' ? 'Rendering the results \\u2026' : 'Computing the results \\u2026', s: info + (info?' \\u00b7 ':'') + s + ' s' + done()}; }
function done(){ var m=/^Scenario (\\d+) \\/ (\\d+)$/.exec($('#computing-step-text').text()); return m && $('#computing-overlay').hasClass('active') ? ' \\u00b7 '+m[1]+' of '+m[2]+' scenarios done' : ''; }
function draw(){ if(!el) return; var x=txt(); el.querySelector('.bw-t').textContent=x.t; el.querySelector('.bw-s').textContent=x.s; }
function show(id){ on=id; stage='compute'; t0=Date.now(); if(!el){ el=document.createElement('div'); el.id='busy-window'; el.innerHTML='<div class=\"bw-spin\"></div><div><div class=\"bw-t\"></div><div class=\"bw-s\"></div><div class=\"bw-h\">The result cards appear when this window closes. Large k or many scenarios can take a minute.</div></div>'; document.body.appendChild(el);} el.classList.remove('done'); el.querySelector('.bw-h').textContent='The result cards appear when this window closes. Large k or many scenarios can take a minute.'; el.style.display='flex'; var btn=document.getElementById(id); if(btn) btn.classList.add('bw-busy'); draw(); clearInterval(timer); timer=setInterval(draw,500); }
function hide(){ if(!on) return; on=false; clearInterval(timer); document.querySelectorAll('.bw-busy').forEach(function(b){ b.classList.remove('bw-busy'); }); if(!el) return; el.classList.add('done'); el.querySelector('.bw-t').textContent='Results are ready'; el.querySelector('.bw-s').textContent=''; el.querySelector('.bw-h').textContent=''; setTimeout(function(){ if(!on){ el.style.display='none'; el.classList.remove('done'); } }, 1100); }
document.addEventListener('click', function(e){ var b=e.target.closest&&e.target.closest('#simulate_data, #nf_run'); if(!b) return; if(on){ e.stopImmediatePropagation(); e.preventDefault(); return; } show(b.id); }, true);
$(document).on('shiny:value', function(){ if(on && el){ stage='render'; el.style.display='flex'; draw(); } });
$(document).on('shiny:idle', function(){ if(on) setTimeout(function(){ if(on && !$('html').hasClass('shiny-busy')) hide(); }, 400); });
})();")),
    tags$script(HTML("(function(){ function c(){ var m=document.querySelector('.bslib-sidebar-layout > .main'); if(!m) return; var r=m.getBoundingClientRect(); document.documentElement.style.setProperty('--compute-x', (r.left + r.width/2) + 'px'); } window.addEventListener('resize', c); document.addEventListener('transitionend', c, true); setInterval(c, 250); document.addEventListener('DOMContentLoaded', c); })();")),
    tags$style(HTML("
:root {
  --bg: #f6f8f8;
  --panel: #ffffff;
  --line: #e7ebee;
  --line-soft: #eef1f3;
  --text: #1f2a37;
  --muted: #3b4655;
  --ink: #0f1f1c;
  --teal: #0b5c55;
  --teal-strong: #0a4f49;
  --teal-soft: #f0faf7;
  --teal-line: #cfe9e2;
  --neutral-soft: #f5f7f8;
  --amber: #b26b00;
  --amber-soft: #fff8ec;
  --radius: 12px;
  --radius-sm: 9px;
}

/* AAA contrast: links and tabs */
a, .nav-link, .navbar a { color: #004b78; }
.nav-tabs .nav-link { --bs-nav-link-color: #004b78; --bs-nav-link-hover-color: #00263f; }
.nav-tabs .nav-link:not(.active) { color: #004b78 !important; }
.nav-link.active { color: #111827; }

* {
  font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', system-ui, sans-serif;
}

body {
  background: var(--bg);
  color: var(--text);
}

/* Tighten the gap between the sidebar and the card content */
.bslib-sidebar-layout > .main,
.bslib-page-sidebar > .main,
.bslib-sidebar-layout .main {
  padding: 0.7rem 1rem 0.7rem 0.9rem !important;
}

.sim-circle {
  width: 92px;
  height: 92px;
  margin: 0 auto 20px auto;
  border-radius: 100%;
  background: conic-gradient(var(--teal) 0%, #5ec2b1 40%, #d7efe9 70%, var(--teal) 100%);
  animation: rotateCircle 1.1s linear infinite;
  position: relative;
}

.sim-circle::after {
  content: '';
  position: absolute;
  inset: 11px;
  border-radius: 100%;
  background: white;
}

@keyframes rotateCircle {
  from { transform: rotate(0deg); }
  to { transform: rotate(360deg); }
}

@keyframes notif-spin {
  from { transform: rotate(0deg); }
  to   { transform: rotate(360deg); }
}
.notif-spinner {
  display: inline-block;
  width: 13px; height: 13px;
  border: 2px solid rgba(255,255,255,0.4);
  border-top-color: #fff;
  border-radius: 50%;
  animation: notif-spin 0.75s linear infinite;
  vertical-align: middle;
  margin-right: 7px;
  flex-shrink: 0;
}
.notif-body {
  display: flex;
  align-items: center;
  gap: 4px;
  font-size: 13px;
}

/* ---------- Centered computing overlay ---------- */
#computing-overlay {
  display: none;
  position: fixed;
  inset: 0;
  z-index: 9999;
  background: rgba(15, 23, 42, 0.55);
  backdrop-filter: blur(3px);
  -webkit-backdrop-filter: blur(3px);
  align-items: center;
  justify-content: center;
}
#computing-overlay.active {
  display: flex;
}
.computing-card {
  background: #fff;
  border-radius: 14px;
  box-shadow: 0 24px 64px rgba(15,23,42,0.22);
  padding: 36px 48px;
  display: flex;
  flex-direction: column;
  align-items: center;
  gap: 18px;
  min-width: 320px;
  max-width: 480px;
  text-align: center;
}
@keyframes overlay-spin {
  from { transform: rotate(0deg); }
  to   { transform: rotate(360deg); }
}
.computing-ring {
  width: 52px; height: 52px;
  border: 5px solid #e2e8f0;
  border-top-color: var(--accent, #0ea5e9);
  border-radius: 50%;
  animation: overlay-spin 0.8s linear infinite;
  flex-shrink: 0;
}
.computing-title {
  font-size: 16px;
  font-weight: 700;
  color: #1e293b;
  line-height: 1.3;
}
.computing-sub {
  font-size: 13px;
  color: #334155;
  line-height: 1.4;
}
.computing-progress-wrap {
  width: 100%;
  height: 6px;
  background: #e2e8f0;
  border-radius: 99px;
  overflow: hidden;
}
.computing-progress-bar {
  height: 100%;
  background: var(--accent, #0ea5e9);
  border-radius: 99px;
  transition: width 0.25s ease;
}
.computing-progress-bar.indeterminate {
  width: 40% !important;
  animation: prog-slide 1.2s ease-in-out infinite;
}
.computing-progress-wrap:has(.indeterminate) {
  display: none;
}
@keyframes prog-slide {
  0%   { transform: translateX(-100%); }
  100% { transform: translateX(350%); }
}
.computing-step {
  font-size: 12px;
  color: #334155;
  font-variant-numeric: tabular-nums;
  min-height: 16px;
}

.sim-title {
  font-weight: 700;
  font-size: 1.1rem;
  color: var(--ink);
}

.sim-sub {
  font-size: 0.9rem;
  color: var(--muted);
  margin-top: 6px;
}

.sim-progress {
  height: 8px;
  border-radius: 999px;
  background: var(--line-soft);
  overflow: hidden;
  margin-top: 20px;
}

.sim-progress-bar {
  height: 100%;
  width: 0%;
  background: var(--teal);
  transition: width .25s ease;
}

/* ---------- Modal backdrop ---------- */
.modal-backdrop {
  opacity: 0.85 !important;
  backdrop-filter: blur(12px);
  -webkit-backdrop-filter: blur(12px);
}

.sidebar,
.bslib-sidebar-layout > .sidebar,
.bslib-sidebar-layout > .sidebar > .sidebar-content {
  background: #e2e8f0 !important;
  border-right: 1px solid var(--line);
}
.bslib-sidebar-layout > .sidebar > .sidebar-content {
  gap: 0 !important;
  padding-top: 0.6rem !important;
  padding-bottom: 0.6rem !important;
}

.sidebar .shiny-input-container,
.sidebar .form-group,
.sidebar .mb-3 {
  margin-bottom: 0.16rem !important;
}
.sidebar .shiny-panel-conditional {
  margin: 0 !important;
  padding: 0 !important;
}

.sidebar label {
  margin-bottom: 0.1rem !important;
  font-size: 0.82rem;
  color: var(--muted);
  font-weight: 600;
}

.sidebar .form-control,
.sidebar .form-select {
  height: 32px !important;
  padding: 3px 9px !important;
  font-size: 0.86rem;
  border-radius: var(--radius-sm);
  border: 1px solid var(--line);
  box-shadow: none !important;
  background: #fff;
  transition: border-color 0.15s ease, box-shadow 0.15s ease;
}

.sidebar-section-title {
  font-size: 0.68rem;
  letter-spacing: 0.09em;
  text-transform: uppercase;
  color: #334155;
  font-weight: 700;
  margin-top: 0;
  margin-bottom: 0.22rem;
}

.sidebar-sublabel {
  font-size: 0.72rem;
  font-weight: 600;
  color: var(--muted);
  margin-top: 0.3rem;
  margin-bottom: 0.1rem;
}

.sidebar-divider {
  height: 2px;
  background: #ffffff;
  margin: 0.55rem 0;
  opacity: 0.7;
}

.sidebar-micro-gap {
  height: 0.3rem;
}

.sidebar-row {
  display: flex;
  gap: 6px;
  align-items: flex-start;
}
.sidebar-row > div {
  min-width: 0;
}
.sidebar-col        { flex: 1; }
.sidebar-col-narrow { flex: 0 0 60px; }

.sidebar-note {
  font-size: 0.71rem;
  line-height: 1.3;
  color: #334155;
  margin-top: 0.2rem;
}
.stale-warning {
  font-size: 0.72rem;
  color: #78350f;
  display: flex;
  align-items: center;
  gap: 5px;
  padding: 4px 7px;
  background: #fffbeb;
  border: 1px solid #fde68a;
  border-radius: 6px;
  margin-top: 3px;
  animation: blink5 2.5s step-start 1 forwards;
}
.stale-warning .fa,
.stale-warning .fas {
  color: #78350f !important;
  opacity: 1 !important;
  font-size: 0.75rem;
}
@keyframes blink5 {
  0%,20%,40%,60%,80% { opacity: 0; }
  10%,30%,50%,70%,90%,100% { opacity: 1; }
}
@keyframes blink3 {
  0%,16%,33% { opacity: 0; }
  10%,25%,42%,100% { opacity: 1; }
}
.tau-warning {
  animation: blink5 2.5s step-start 1 forwards;
}
.wrong-side-warning {
  animation: blink5 2.5s step-start 1 forwards;
}

.sidebar-btn,
.sidebar-btn-primary {
  width: 100%;
  border-radius: var(--radius-sm) !important;
  font-weight: 600 !important;
  text-align: left !important;
  transition: background 0.15s ease, border-color 0.15s ease,
              color 0.15s ease, box-shadow 0.15s ease;
}

.sidebar-btn {
  background: #f8fafc !important;
  border: 1px solid var(--line) !important;
  color: var(--text) !important;
}
.sidebar-btn:hover {
  border-color: var(--teal-line) !important;
  color: var(--teal-strong) !important;
  background: var(--teal-soft) !important;
  box-shadow: 0 1px 4px rgba(15,118,110,0.10) !important;
}
.sidebar-btn:active {
  background: #d1fae5 !important;
  box-shadow: inset 0 1px 3px rgba(15,118,110,0.15) !important;
}

.sidebar-btn .fa,
.sidebar-btn .fas,
.sidebar-btn .far {
  width: 1.1em;
  text-align: center;
  margin-right: 0.45em;
  opacity: 0.65;
  transition: opacity 0.15s ease;
}
.sidebar-btn:hover .fa,
.sidebar-btn:hover .fas,
.sidebar-btn:hover .far {
  opacity: 1;
}

.sidebar-btn-primary {
  background: var(--teal) !important;
  border: 1px solid var(--teal) !important;
  color: #fff !important;
  box-shadow: 0 1px 5px rgba(15,118,110,0.25);
}
.sidebar-btn-primary:hover {
  background: #0a4f49 !important;
  box-shadow: 0 2px 8px rgba(15,118,110,0.35) !important;
}
.sidebar-btn-primary .fa,
.sidebar-btn-primary .fas {
  width: 1.1em;
  text-align: center;
  margin-right: 0.45em;
  opacity: 0.85;
}
.sidebar-btn-primary:hover {
  background: var(--teal-strong) !important;
  border-color: var(--teal-strong) !important;
}

.form-control:focus,
.form-select:focus {
  border-color: var(--teal) !important;
  box-shadow: 0 0 0 3px rgba(15, 118, 110, 0.12) !important;
}

.btn:focus,
.btn:focus-visible {
  box-shadow: 0 0 0 3px rgba(15, 118, 110, 0.18) !important;
}

input[type=number]::-webkit-outer-spin-button,
input[type=number]::-webkit-inner-spin-button {
  -webkit-appearance: none;
  margin: 0;
}
input[type=number] {
  -moz-appearance: textfield;
}

.dashboard-shell {
  padding-top: 0.05rem;
}

.dashboard-header {
  background: var(--panel);
  border: 1px solid var(--line);
  border-radius: var(--radius);
  box-shadow: none;
  padding: 1.1rem 1.2rem 1rem 1.2rem;
  margin-bottom: 0.95rem;
}
.dashboard-header-text {
  flex: 1 1 auto;
  min-width: 0;
}
.app-version {
  flex: 0 0 auto;
  text-decoration: none;
  font-size: 0.72rem;
  font-weight: 600;
  color: var(--muted);
  background: var(--bs-light, #f3f4f6);
  border: 1px solid var(--line);
  border-radius: 99px;
  padding: 2px 9px;
  white-space: nowrap;
  letter-spacing: 0.03em;
}
.app-feedback-link {
  font-size: 0.72rem;
  font-weight: 600;
  color: var(--muted);
  background: var(--bs-light, #f3f4f6);
  border: 1px solid var(--line);
  border-radius: 99px;
  padding: 2px 9px;
  white-space: nowrap;
  letter-spacing: 0.03em;
  text-decoration: none;
}
.app-feedback-link:hover {
  color: #0b5c55;
  border-color: #0b5c55;
  background: #f0fdf9;
  text-decoration: none;
}
.sidebar-footer {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 6px;
  margin-top: auto;
  padding-top: 0.6rem;
}
.session-btn-group {
  display: flex;
  flex-direction: column;
  gap: 5px;
}
.btn-session-save {
  width: 100%;
  background: #f1f5f9;
  border: 1px solid #cbd5e1;
  color: #334155;
  font-size: 11.5px;
  padding: 4px 10px;
  border-radius: 5px;
  text-align: left;
}
.btn-session-save:hover:not(:disabled) {
  background: #e2e8f0;
  border-color: #334155;
  color: #1e293b;
}
.btn-session-save:disabled, .btn-session-save[disabled] {
  opacity: 0.45;
  cursor: not-allowed;
}
.session-restore-wrap { margin: 0; }
.session-restore-wrap .form-group { margin-bottom: 0; }
.session-restore-wrap .input-group {
  display: block;
}
.session-restore-wrap .input-group-btn {
  display: block;
  width: 100%;
}
.session-restore-wrap .input-group-btn .btn {
  width: 100%;
  font-size: 11.5px;
  background: #f1f5f9;
  border: 1px solid #cbd5e1;
  color: #334155;
  padding: 4px 10px;
  border-radius: 5px;
  text-align: left;
}
.session-restore-wrap .input-group-btn .btn:hover {
  background: #e2e8f0;
  border-color: #334155;
  color: #1e293b;
}
.session-restore-wrap .form-control {
  display: none;
}
/* ---------- Easter egg ---------- */
#easter-toast {
  position: fixed;
  top: 50%;
  left: 50%;
  transform: translate(-50%, -44%) scale(0.96);
  background: #ffffff;
  border: 1px solid #d1d5db;
  border-radius: 16px;
  padding: 28px 36px;
  font-size: 1.05rem;
  line-height: 1.7;
  color: #374151;
  box-shadow: 0 12px 40px rgba(0,0,0,0.22);
  z-index: 9999;
  max-width: 480px;
  width: 90%;
  opacity: 0;
  transition: opacity 0.35s, transform 0.35s;
  pointer-events: none;
}
#easter-toast.swiftie-toast-show {
  opacity: 1;
  transform: translate(-50%, -50%) scale(1);
}

.dashboard-title {
  font-size: 1.2rem;
  font-weight: 700;
  letter-spacing: -0.01em;
  color: var(--ink);
  margin-bottom: 0.18rem;
}

.dashboard-subtitle {
  font-size: 0.88rem;
  color: var(--muted);
  margin-bottom: 0.85rem;
}

.summary-strip {
  display: grid;
  grid-template-columns: repeat(5, minmax(110px, 1fr));
  gap: 0.6rem;
}

.summary-pill {
  background: var(--neutral-soft);
  border: 1px solid var(--line-soft);
  border-radius: var(--radius-sm);
  padding: 0.6rem 0.78rem;
  box-shadow: none;
}

.summary-pill-label {
  font-size: 0.65rem;
  text-transform: uppercase;
  letter-spacing: 0.07em;
  color: #334155;
  font-weight: 700;
  margin-bottom: 0.18rem;
}

.summary-pill-value {
  font-size: 0.98rem;
  font-weight: 700;
  color: var(--text);
}

.row-container {
  display: flex;
  gap: 0.85rem;
  margin-bottom: 0.95rem;
  align-items: flex-start;
}

/* Narrow left column holding the N input, total, and Show-plot button */
.row-side {
  flex: 0 0 188px;
  width: 188px;
  display: flex;
  flex-direction: column;
  gap: 0.55rem;
}

.n-input {
  width: 100%;
}

.n-input .form-control {
  border-radius: var(--radius-sm);
  border: 1px solid var(--line);
  box-shadow: none !important;
  background: #fff;
}

.n-input .control-label {
  font-size: 0.77rem !important;
  font-weight: 600 !important;
  color: var(--muted) !important;
  white-space: normal !important;
  line-height: 1.18 !important;
}

.n-total-display {
  width: 100%;
}

.row-controls {
  width: 100%;
}

.row-controls .btn {
  width: 100%;
  border-radius: var(--radius-sm);
  font-weight: 600;
  background: #fff;
  border: 1px solid var(--line);
  color: var(--text);
  transition: background 0.15s ease, border-color 0.15s ease, color 0.15s ease;
}
.row-controls .btn:hover {
  border-color: var(--teal-line);
  color: var(--teal-strong);
  background: var(--teal-soft);
}

.scroll-row {
  display: grid;
  grid-auto-flow: column;
  grid-auto-columns: minmax(330px, max-content);
  gap: 0.85rem;
  overflow-x: auto;
  overflow-y: hidden;
  flex: 1 1 0;
  min-width: 0;
  padding-left: 0;
  padding-bottom: 12px;
  align-items: stretch !important;
  scroll-behavior: auto !important;
}

.scroll-row::-webkit-scrollbar {
  height: 9px;
}

.scroll-row::-webkit-scrollbar-track {
  background: var(--line-soft);
  border-radius: 999px;
}

.scroll-row::-webkit-scrollbar-thumb {
  background: #cdd6dd;
  border-radius: 999px;
}
.scroll-row::-webkit-scrollbar-thumb:hover {
  background: #b6c1c9;
}

.scenario-card {
  background: var(--panel);
  border: 1px solid var(--line) !important;
  border-radius: var(--radius) !important;
  box-shadow: none;
  overflow: hidden;
  position: relative;
  transition: border-color 0.15s ease;
}
.scenario-card:hover {
  border-color: #d6dde2 !important;
}

.card-top-accent {
  height: 3px;
  background: var(--teal);
}

.scenario-card-header {
  background: #ffffff;
  border-bottom: 1px solid var(--line);
  padding: 0.85rem 1rem !important;
}

.scenario-card-title {
  font-size: 0.98rem;
  font-weight: 700;
  color: var(--ink);
  line-height: 1.1;
}

.card-body {
  padding: 0.9rem 0.95rem 0.95rem 0.95rem !important;
}

.card-section {
  margin-bottom: 0.8rem;
  padding: 0.72rem 0.78rem;
  background: var(--neutral-soft);
  border: 1px solid var(--line-soft);
  border-radius: var(--radius-sm);
}

.card-section-title {
  font-size: 0.66rem;
  text-transform: uppercase;
  letter-spacing: 0.09em;
  color: #334155;
  font-weight: 700;
  margin-bottom: 0.52rem;
}

.input-two-col {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 0.62rem;
}

.input-stack .control-label,
.hyp-row .control-label {
  white-space: normal !important;
  line-height: 1.18 !important;
  font-size: 0.77rem !important;
  color: var(--muted) !important;
  font-weight: 600 !important;
}

.input-stack .form-control,
.hyp-row .form-control,
.hyp-row .form-select {
  border-radius: var(--radius-sm);
  border: 1px solid var(--line);
  box-shadow: none !important;
  background: #fff;
}

.hyp-row {
  display: grid;
  grid-template-columns: 0.88fr 1.12fr;
  gap: 0.62rem;
  align-items: start;
  margin-bottom: 0.5rem;
}

.hyp-row:last-child {
  margin-bottom: 0;
}

.wiggle-pill {
  display: inline-flex;
  align-items: center;
  justify-content: center;
  margin-top: 0.2rem;
  padding: 0.18rem 0.5rem;
  border-radius: 999px;
  background: var(--teal-soft);
  color: var(--teal-strong);
  font-size: 0.67rem;
  font-weight: 600;
  border: 1px solid var(--teal-line);
}

.metric-grid {
  display: grid;
  grid-template-columns: repeat(2, 1fr);
  gap: 0.58rem;
  margin-bottom: 0.72rem;
}

.metric-tile {
  border-radius: var(--radius-sm);
  padding: 0.62rem 0.66rem;
  border: 1px solid var(--line);
  background: #fff;
  box-shadow: none;
  display: flex;
  flex-direction: column;
  min-height: 4.5rem;
}

.metric-tile.accent-blue {
  background: var(--teal-soft);
  border-color: var(--teal-line);
}
.metric-tile.accent-blue .metric-value {
  color: var(--teal-strong);
}

.metric-tile.accent-green {
  background: var(--neutral-soft);
  border-color: var(--line);
}

.metric-tile.accent-amber {
  background: var(--amber-soft);
  border-color: #f1e0bf;
}

.metric-tile.accent-neutral {
  background: var(--neutral-soft);
  border-color: var(--line);
}

.metric-label {
  font-size: 0.66rem;
  color: var(--muted);
  font-weight: 700;
  line-height: 1.12;
  margin-bottom: 0.24rem;
}

.metric-value {
  font-size: 0.95rem;
  font-weight: 700;
  color: var(--text);
}

.card-table-section {
  padding: 0;
  background: transparent;
  border: none;
  margin-bottom: 0.68rem;
}

.bf-summary-table {
  width: 100%;
  border-collapse: separate;
  border-spacing: 0;
  table-layout: fixed;
  font-size: 0.74rem;
  border-radius: var(--radius-sm);
  overflow: hidden;
  border: 1px solid var(--line);
  background: #fff;
  box-shadow: none;
}

.bf-summary-table thead th {
  background: var(--neutral-soft);
  font-weight: 700;
  color: var(--muted);
}

.bf-summary-table th,
.bf-summary-table td {
  border-bottom: 1px solid var(--line-soft);
  padding: 7px 6px;
  text-align: center;
  vertical-align: middle;
}

.bf-summary-table tbody tr:last-child td {
  border-bottom: none;
}

.bf-summary-table tbody tr:nth-child(2) td {
  background: var(--teal-soft);
}

.bf-summary-table th:first-child,
.bf-summary-table td:first-child {
  text-align: left;
  font-weight: 600;
  width: 38%;
}

.card-button-row {
  display: flex;
  gap: 0.55rem;
}

.card-btn {
  flex: 1 1 0;
  border-radius: var(--radius-sm) !important;
  font-weight: 600 !important;
  border: 1px solid var(--line) !important;
  background: #fff !important;
  color: var(--text) !important;
  transition: background 0.15s ease, border-color 0.15s ease, color 0.15s ease;
}
.card-btn:hover {
  border-color: var(--teal-line) !important;
  color: var(--teal-strong) !important;
  background: var(--teal-soft) !important;
}

.shiny-input-container,
.form-group,
.mb-3 {
  margin-bottom: 0.46rem !important;
}

.js-plotly-plot .plotly .modebar {
  background: rgba(255,255,255,0.6) !important;
  border-radius: var(--radius-sm) !important;
}

/* ---------- Apply-to-all box ---------- */
.apply-all-box {
  margin-bottom: 14px;
  padding: 12px 14px;
  background: #f8fafc;
  border: 1px solid #e2e8f0;
  border-radius: 8px;
  width: fit-content;
}
.apply-all-title {
  font-size: 11px;
  font-weight: 700;
  color: #374151;
  letter-spacing: 0.07em;
  text-transform: uppercase;
  margin-bottom: 10px;
}
.apply-all-row {
  display: flex;
  align-items: flex-end;
  gap: 10px;
  margin-bottom: 10px;
  flex-wrap: nowrap;
}
.apply-all-row:last-child { margin-bottom: 0; }
.apply-all-row .form-group { margin-bottom: 0 !important; }
.apply-all-divider {
  height: 1px;
  background: #e2e8f0;
  margin: 10px 0;
}
.apply-all-btn {
  white-space: nowrap;
  margin-bottom: 1px;
}

/* ---------- Hypothesis tab ---------- */
.hyp-tab-shell { max-width: 1200px; margin-left: auto; margin-right: auto; }
.bslib-page-main { overflow-x: clip; min-width: 0; }
.bslib-page-main .row-container, .bslib-page-main .row-container > * { min-width: 0; }
.bslib-page-main .tabbable > .nav { position: sticky; top: 0; z-index: 30; background: var(--bslib-sidebar-main-bg, var(--bs-body-bg, #fff)); box-shadow: 0 -16px 0 var(--bslib-sidebar-main-bg, var(--bs-body-bg, #fff)); }
.tab-pane[data-value=sample_size] { max-width: 960px; margin-left: auto; margin-right: auto; }
.tab-pane[data-value=sample_size] > div:last-child { margin-left: auto; margin-right: auto; }
.tab-pane[data-value=violations], .tab-pane[data-value=data_analysis] { max-width: 1108px; margin-left: auto; margin-right: auto; }
.hyp-table-box {
  padding: 12px 14px;
  background: #f8fafc;
  border: 1px solid #e2e8f0;
  border-radius: 8px;
}
.hyp-tab-shell table tbody tr:hover { background: #eef2f7; }
.hyp-tab-shell table th, .hyp-tab-shell table td { border-bottom: 1px solid #e2e8f0; }

/* ---------- Card hypothesis badge ---------- */
.dropdown-menu .dropdown-item.btn, .dropdown-menu .dropdown-item.shiny-download-link { display: block; width: 100%; text-align: left; border: 0; background: transparent; font-size: 0.82rem; padding: 5px 14px; color: #1f2a37; }
.dropdown-menu .dropdown-item:hover { background: #f1f5f9; }
.session-btn-group { flex-direction: row !important; flex-wrap: wrap; align-items: center; gap: 6px !important; }
.session-btn-group .btn-session-save { width: auto; }
.session-btn-group .session-restore-wrap { width: auto; }
.session-btn-group .session-restore-wrap .input-group-btn { width: auto; }
.session-btn-group .session-restore-wrap .input-group-btn .btn { width: auto; }
.info-tip { position: relative; display: inline-block; margin-left: 6px; color: #94a3b8; font-size: 0.8em; font-weight: 400; cursor: help; outline: none; }
.info-tip:hover, .info-tip:focus { color: #0b5c55; }
.info-tip:hover::after, .info-tip:focus::after { content: attr(data-tip); position: absolute; left: 0; top: 140%; z-index: 2000; width: 320px; max-width: 80vw; white-space: normal; text-transform: none; letter-spacing: 0; background: #1f2a37; color: #fff; font-size: 12px; font-weight: 400; line-height: 1.4; padding: 8px 10px; border-radius: 6px; box-shadow: 0 4px 14px rgba(0,0,0,.2); }
.sidebar .info-tip:hover::after, .sidebar .info-tip:focus::after { width: 230px; }
details.card-single-group > summary { cursor: pointer; list-style: none; margin: 0; }
details.card-single-group > summary::-webkit-details-marker { display: none; }
details.card-single-group > summary::before { content: '\\25B8  '; }
details.card-single-group[open] > summary::before { content: '\\25BE  '; }
details.card-single-group[open] > summary { margin-bottom: 0.6rem; }
.vi-opts { display: flex; flex-wrap: wrap; gap: 10px; }
.vi-opts .form-group { margin: 0; width: auto; }
.vi-opts .shiny-options-group { display: inline-flex; gap: 0 !important; border: 1px solid #0b5c55; border-radius: 6px; overflow: hidden; }
.vi-opts .shiny-options-group label.radio-inline { margin: 0 !important; padding: 0 !important; cursor: pointer; }
.vi-opts label.radio-inline input { position: absolute; opacity: 0; margin: 0; }
.vi-opts label.radio-inline span { display: block; padding: 5px 12px; font-size: 0.82rem; color: #0b5c55; background: #fff; }
.vi-opts label.radio-inline input:checked + span { background: #0b5c55; color: #fff; }
.vi-opts label.radio-inline input:focus-visible + span { text-decoration: underline; }
#simulate_data, #nf_run, #vi_run { font-size: 1.02rem !important; font-weight: 600; padding: 9px 26px !important; border-radius: 9px !important; box-shadow: 0 2px 8px rgba(11,92,85,.28); letter-spacing: 0.01em; }
#simulate_data:hover, #nf_run:hover, #vi_run:hover { box-shadow: 0 3px 12px rgba(11,92,85,.4); }
#simulate_data .fa, #nf_run .fa, #vi_run .fa { margin-right: 4px; }
/* ---- calm sidebar (Fairy-like): white, hairlines, more air ---- */
.sidebar, .bslib-sidebar-layout > .sidebar, .bslib-sidebar-layout > .sidebar > .sidebar-content { background: #ffffff !important; border-right: 1px solid #e2e6ee !important; }
.bslib-sidebar-layout > .sidebar > .sidebar-content { padding: 1.1rem 1.1rem 0.9rem !important; gap: 0 !important; }
.sidebar .shiny-input-container, .sidebar .form-group, .sidebar .mb-3 { margin-bottom: 0.75rem !important; }
.sidebar label, .sidebar .control-label { font-size: 0.8rem !important; font-weight: 500 !important; color: #667085 !important; margin-bottom: 0.25rem !important; }
.sidebar .form-control, .sidebar .form-select { height: 34px !important; border: 1px solid #e2e6ee !important; border-radius: 8px !important; background: #fbfcfd !important; font-size: 0.9rem !important; }
.sidebar .form-control:focus, .sidebar .form-select:focus { border-color: #0b5c55 !important; background: #fff !important; }
.sidebar .radio label, .sidebar .form-check-label { font-size: 0.82rem !important; color: #1f2430 !important; font-weight: 400 !important; }
.sidebar .radio, .sidebar .form-check { margin-bottom: 0.25rem; }
.sidebar-section-title { text-transform: none !important; letter-spacing: 0 !important; font-size: 0.8rem !important; font-weight: 600 !important; color: #1f2430 !important; margin: 0.2rem 0 0.5rem !important; }
.sidebar-divider { height: 1px !important; background: #e2e6ee !important; opacity: 1 !important; margin: 0.9rem 0 !important; }
.sidebar-more > summary { text-transform: none !important; letter-spacing: 0 !important; font-size: 0.8rem !important; font-weight: 600 !important; color: #1f2430 !important; }
.btn-session-save, .session-restore-wrap .input-group-btn .btn { background: #fff !important; border: 1px solid #e2e6ee !important; border-radius: 8px !important; color: #475569 !important; font-size: 0.78rem !important; padding: 5px 11px !important; }
.btn-session-save:hover:not(:disabled), .session-restore-wrap .input-group-btn .btn:hover { background: #f4f6fa !important; border-color: #cbd5e1 !important; }
.sidebar details.tau-warning, .sidebar details.wrong-side-warning { background: #fff8ed !important; border: 1px solid #fde4bd !important; color: #92400e !important; border-radius: 8px !important; padding: 6px 10px !important; font-size: 0.78rem !important; }
.sidebar .app-version, .sidebar .app-feedback-link { font-size: 0.72rem; color: #94a3b8 !important; }
/* ---- calm main area ---- */
.card-section-title, .card-single-title { text-transform: none !important; letter-spacing: 0 !important; font-size: 0.8rem !important; font-weight: 600 !important; color: #667085 !important; }
.card-single-title { color: #1f2430 !important; }
.scenario-card .metric-label { text-transform: none !important; letter-spacing: 0 !important; font-size: 0.72rem !important; font-weight: 600 !important; color: #667085 !important; }
.dashboard-header { border: 0 !important; background: transparent !important; padding: 0.4rem 0.2rem 0.2rem !important; margin-bottom: 0.4rem !important; }
.dashboard-title { font-size: 1.15rem !important; font-weight: 600 !important; color: #1f2430; }
.scenario-card { border: 1px solid #e2e6ee !important; border-radius: 14px !important; box-shadow: 0 1px 3px rgba(16,24,40,.04) !important; }
.scenario-card .card-header { background: transparent !important; border-bottom: 0 !important; }
.card-hyp-badge { background: #f8fafc !important; border: 0 !important; }
.nav-tabs { border-bottom: 1px solid #e2e6ee !important; }
.nav-tabs .nav-link { font-size: 0.92rem; }
/* floating, centred compute button (as the Go button in the Fairy app) */
#nf_run, #vi_run { position: fixed !important; bottom: 24px; left: var(--compute-x, 60%); transform: translateX(-50%); z-index: 1040; font-size: 1.1rem !important; padding: 12px 40px !important; border-radius: 999px !important; box-shadow: 0 6px 22px rgba(11,92,85,.38) !important; }
#nf_run:hover, #vi_run:hover { transform: translateX(-50%) translateY(-1px); }
.bslib-sidebar-layout > .main { padding-bottom: 5.5rem !important; }
.vi-group { border: 1px solid #e2e6ee; border-radius: 10px; padding: 8px 12px 4px; margin: 0 0 10px; background: #fff; max-width: 1100px; }
.vi-group-title { font-size: 0.8rem; color: #667085; margin-bottom: 4px; }
.vi-combo { background: #f4faf8; border-color: #cfe3de; }
.vi-combo .vi-group-title { color: #0b5c55; }
.vi-grid-combo { grid-template-columns: minmax(0,1fr) auto minmax(0,1fr) auto minmax(0,1fr) !important; align-items: end; }
.vi-times { font-size: 1.4rem; color: #0b5c55; padding-bottom: 12px; line-height: 1; }
.compute-dock { bottom: calc(22px + var(--dock-hidden, 0px)) !important; }
#nf_run { bottom: calc(24px + var(--dock-hidden, 0px)) !important; }
.compute-dock { flex-wrap: wrap; justify-content: center; width: max-content; max-width: calc(2 * (100vw - var(--compute-x, 60vw)) - 16px); border-radius: 26px; }
.compute-dock .btn { white-space: nowrap; }
#simulate_data.bw-busy, #nf_run.bw-busy { opacity: .55; pointer-events: none; cursor: progress; }
body:has(#busy-window[style*=flex]) #computing-overlay { display: none !important; }
/* many result cards: the browser only lays out and paints the ones near the screen */
#wait-pill { position: fixed; z-index: 10450; left: var(--compute-x, 50%); top: var(--mid-y, 45vh); transform: translate(-50%, -50%); display: none; align-items: center; gap: 18px; min-width: 300px; background: #fff; border: 2px solid #0b5c55; border-radius: 16px; box-shadow: 0 0 0 100vmax rgba(15,23,42,.18), 0 18px 60px rgba(16,24,40,.35); padding: 22px 30px; font-size: 1.2rem; font-weight: 700; color: #0f1f1c; white-space: nowrap; pointer-events: none; }
#wait-pill.on { display: flex; }
.wp-spin { flex: none; width: 34px; height: 34px; border: 4px solid #cfe9e2; border-top-color: #0b5c55; border-radius: 50%; animation: pwqrspin .8s linear infinite; }
#vi_busy { display: none !important; }
.shiny-download-link.bw-busy { opacity: .55; cursor: progress; }
body:has(#computing-overlay.active) #wait-pill, body:has(#busy-window[style*=flex]) #wait-pill { display: none !important; }
/* keep numbers on one line and tiles aligned across cards */
.scenario-card .card-table-section table.bf-summary-table { table-layout: auto !important; }
.scenario-card .card-table-section table.bf-summary-table td:first-child, .scenario-card .card-table-section table.bf-summary-table th:first-child { width: auto !important; }
.scenario-card .card-table-section table td, .scenario-card .card-table-section table th { white-space: nowrap !important; font-size: 0.76rem !important; padding-left: 5px !important; padding-right: 5px !important; }
.scenario-card .metric-label { min-height: 5.6em !important; font-size: 0.7rem !important; }
.scenario-card .metric-label small, .scenario-card .metric-label .metric-sub { display: block; white-space: nowrap; }
.compute-dock { position: fixed; bottom: 22px; left: var(--compute-x, 60%); transform: translateX(-50%); z-index: 1040; display: flex; align-items: center; gap: 10px; background: rgba(255,255,255,.94); padding: 7px 12px; border-radius: 999px; box-shadow: 0 6px 22px rgba(11,92,85,.28); }
.compute-dock #simulate_data, .compute-dock #vi_run { position: static !important; transform: none !important; box-shadow: none !important; }
.dock-after { display: none; }
.dock-after.on { display: contents; }
.compute-dock .dropdown-menu { margin-bottom: 16px !important; }
.compute-dock .dock-btn, .compute-dock .dropdown > .btn { border-radius: 999px; padding: 6px 14px; }
#busy-window { position: fixed; z-index: 10400; left: var(--compute-x, 50%); top: var(--mid-y, 45vh); transform: translate(-50%, -50%); display: none; align-items: center; gap: 16px; background: #fff; border: 1px solid #e2e6ee; border-radius: 16px; padding: 18px 26px; box-shadow: 0 14px 44px rgba(16,24,40,.22); pointer-events: none; max-width: 440px; }
#busy-window.done .bw-spin { border-color: #0b5c55; animation: none; position: relative; }
#busy-window.done .bw-spin::after { content: '\\2713'; position: absolute; left: 50%; top: 50%; transform: translate(-50%,-52%); color: #0b5c55; font-weight: 700; }
#busy-window .bw-t { font-size: 1.05rem; font-weight: 600; color: #1f2430; }
#busy-window .bw-s { font-size: 0.85rem; color: #0b5c55; margin-top: 2px; }
#busy-window .bw-h { font-size: 0.78rem; color: #667085; margin-top: 6px; }
.bw-spin { width: 28px; height: 28px; border: 3px solid #cfe3de; border-top-color: #0b5c55; border-radius: 50%; animation: bwspin 0.8s linear infinite; flex: none; }
@keyframes bwspin { to { transform: rotate(360deg); } }
.sidebar-more > summary { cursor: pointer; font-size: 0.72rem; font-weight: 700; text-transform: uppercase; letter-spacing: 0.08em; color: #334155; padding: 6px 0; }
.sidebar-more[open] > summary { margin-bottom: 6px; }
.card-hyp-badge {
  display: flex; flex-wrap: wrap; gap: 6px 12px; align-items: center;
  padding: 6px 12px 8px; background: #f8fafc; border-bottom: 1px solid #e9eef2;
  font-size: 12px; line-height: 1.4;
}
.card-hyp-badge { margin-bottom: 0.8rem; border-radius: 6px; border-bottom: 0; }
.scenario-card .metric-label { min-height: 3.4em; }
.scenario-card div.card-table-section { margin-bottom: 0.55rem; }
.scenario-card .card-table-section table td:first-child, .scenario-card .card-table-section table th:first-child { white-space: nowrap; }
.scenario-card > .card-body { flex: 0 0 auto !important; }
.scenario-card > .card-body:last-child { flex: 1 1 auto !important; }
.scenario-card > .card-body:last-child { display: flex; flex-direction: column; }
.scenario-card > .card-body:last-child { gap: 0 !important; }
.scenario-card .card-section, .scenario-card .metric-grid, .scenario-card .card-hyp-badge { margin-bottom: 0.55rem; }
.card-button-row-one { display: block; margin-bottom: 0.2rem; }
.card-button-row-one .card-btn { width: 100%; }
.card-single-group { margin-top: 0.6rem; border-top: 1px solid #e2e8f0; padding-top: 0.7rem; }
.card-single-title { font-size: 0.66rem; text-transform: uppercase; letter-spacing: 0.09em; color: #334155; font-weight: 700; margin-bottom: 0.52rem; }
.scenario-card .card-table-section > .card-section-title { min-height: 0; }
.card-hyp-label { font-size: 10px; font-weight: 700; color: #334155; text-transform: uppercase; letter-spacing: 0.06em; }
.card-hyp-val { font-family: monospace; color: #1e293b; font-size: 12px; }
.card-hyp-sep { color: #475569; }

.modal-content {
  border-radius: var(--radius);
  border: 1px solid var(--line);
  box-shadow: 0 16px 48px rgba(15, 31, 28, 0.14);
}

.modal-header {
  background: #fff;
  border-bottom: 1px solid var(--line);
}

.modal-title {
  font-weight: 700;
  color: var(--ink);
}

.alert {
  border-radius: var(--radius-sm);
  border: 1px solid var(--line);
}
.alert-info {
  background: var(--teal-soft);
  border-color: var(--teal-line);
  color: var(--teal-strong);
}
.alert-warning {
  background: #fff8ec;
  border-color: #f1e0bf;
  color: #5f4308;
}
.results-empty-state {
  padding: 28px 24px;
  color: var(--teal-strong);
  background: var(--teal-soft);
  border: 1px solid var(--teal-line);
  border-radius: var(--radius-sm);
  font-size: 14px;
}
/* consistent gap between tab bar and content across all panels */
.tab-content > .tab-pane { padding-top: 14px; }


.power-controls { margin-bottom: 12px; }
.power-controls-row1 {
  display: flex;
  flex-wrap: nowrap;
  align-items: center;
  gap: 10px;
  margin-bottom: 6px;
}
.power-controls-row1 .btn, .power-controls-row1 .btn-sm {
  white-space: nowrap;
}
.power-controls-row2 {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 6px;
  margin-bottom: 4px;
}
.power-options-line { gap: 12px; }
.power-options-line .form-group, .power-options-line .shiny-input-container { margin-bottom: 0 !important; width: auto; }
.power-options-line .shiny-input-container > label.control-label { display: inline-block; margin: 0 8px 0 0; font-size: 13px; }
.power-options-line .shiny-input-container { display: flex; align-items: center; flex-wrap: wrap; }
.power-options-line .shiny-options-group { display: flex; gap: 12px; }
.power-options-line .radio-inline, .power-options-line .form-check-inline { margin: 0 !important; }
.power-options-line .shiny-input-container > label.control-label { white-space: nowrap; }
.power-options-line #nf_target, .power-options-line #nf_max_n { width: 80px; }
.pa-k-note { color: #374151; font-size: 13px; white-space: nowrap; }
.scenarios-inline {
  display: flex;
  align-items: center;
  gap: 6px;
}
.scenarios-inline .form-group { margin-bottom: 0 !important; }
.scenarios-inline span {
  color: #374151;
  font-size: 13px;
  white-space: nowrap;
}
a.btn.disabled, a.btn[disabled] {
  pointer-events: none;
  opacity: 0.45;
}
.btn-sep {
  width: 1px;
  height: 20px;
  background: #d1d5db;
  flex-shrink: 0;
  margin: 0 3px;
}

#fun_progress_text {
  animation: pulseFunny 1.2s infinite;
  text-align: center;
  font-size: 1.05rem;
  font-weight: 700;
  color: var(--teal);
  margin-bottom: 8px;
}

#fun_progress_subtext {
  text-align: center;
  color: var(--muted);
  font-size: 0.92rem;
}

@keyframes pulseFunny {
  0%   { transform: scale(1); opacity: 0.75; }
  50%  { transform: scale(1.03); opacity: 1; }
  100% { transform: scale(1); opacity: 0.75; }
}

@media (max-width: 1100px) {
  .summary-strip {
    grid-template-columns: repeat(2, minmax(110px, 1fr));
  }
}
/* ---- one look for every feedback window: white card, teal frame, spinner on the left, centred on the visible screen ---- */
#busy-window, #wait-pill, #computing-overlay .computing-card, .pw-qr-card.pw-qr-wait, .pw-toast { box-sizing: border-box !important; width: 380px !important; max-width: calc(100vw - 32px) !important; min-width: 0 !important; background: #fff !important; color: #0f1f1c !important; border: 2px solid #0b5c55 !important; border-radius: 16px !important; padding: 22px 26px !important; text-align: left !important; font-size: 1.15rem; font-weight: 700; white-space: normal !important; }
#busy-window, #wait-pill { box-shadow: 0 0 0 100vmax rgba(15,23,42,.18), 0 18px 60px rgba(16,24,40,.35) !important; gap: 18px !important; }
#computing-overlay { background: rgba(15,23,42,.18) !important; backdrop-filter: none !important; -webkit-backdrop-filter: none !important; }
#computing-overlay .computing-card { position: absolute !important; left: 50%; top: var(--mid-y, 45vh); transform: translate(-50%, -50%); margin: 0 !important; display: grid !important; grid-template-columns: 34px 1fr; column-gap: 18px; align-items: center; box-shadow: 0 18px 60px rgba(16,24,40,.35) !important; }
#computing-overlay .computing-card > * { grid-column: 2; margin: 0 !important; text-align: left !important; }
#computing-overlay .computing-ring { grid-column: 1; grid-row: 1 / span 3; }
#computing-overlay .computing-progress-wrap { display: none !important; }
#computing-overlay .computing-title, #busy-window .bw-t { font-size: 1.15rem !important; font-weight: 700 !important; color: #0f1f1c !important; }
#computing-overlay .computing-sub, #computing-overlay .computing-step, #busy-window .bw-s { font-size: .9rem !important; font-weight: 500 !important; color: #0b5c55 !important; }
#busy-window .bw-h { display: none !important; }
#computing-overlay .computing-ring, #busy-window .bw-spin, .wp-spin, .pw-qr-spin { box-sizing: border-box !important; flex: none; width: 34px !important; height: 34px !important; border: 4px solid #cfe9e2 !important; border-top-color: #0b5c55 !important; border-radius: 50% !important; }
#busy-window.done .bw-spin { border-color: #0b5c55 !important; }
.pw-qr-card.pw-qr-wait { gap: 18px !important; flex-direction: row !important; }
.pw-toast { top: var(--mid-y, 45vh) !important; bottom: auto !important; transform: translate(-50%, -50%) !important; z-index: 10600; box-shadow: 0 18px 60px rgba(16,24,40,.35) !important; text-align: center !important; }
    ")),
    tags$script(HTML("
      window.syncedScrollLeft = 0;
      window.isSyncingScroll = false;

      function getScrollRows() {
        return document.querySelectorAll('.scroll-row');
      }

      function saveScrollPosition() {
        const rows = getScrollRows();
        if (!rows.length) return;
        for (const row of rows) {
          if (row.scrollLeft !== 0) {
            window.syncedScrollLeft = row.scrollLeft;
            return;
          }
        }
        window.syncedScrollLeft = 0;
      }

      function restoreScrollPosition() {
        const rows = getScrollRows();
        rows.forEach(function(row) {
          row.scrollLeft = window.syncedScrollLeft || 0;
        });
      }

      document.addEventListener('scroll', function(e) {
        const target = e.target;
        if (!target.classList || !target.classList.contains('scroll-row')) return;
        if (window.isSyncingScroll) return;

        window.isSyncingScroll = true;
        window.syncedScrollLeft = target.scrollLeft;

        document.querySelectorAll('.scroll-row').forEach(function(row) {
          if (row !== target) row.scrollLeft = window.syncedScrollLeft;
        });

        window.isSyncingScroll = false;
      }, true);

      document.addEventListener('input', function(e) {
        if (e.target.closest('.scroll-row') || e.target.closest('.card') || e.target.closest('.sidebar')) {
          saveScrollPosition();
        }
      }, true);

      document.addEventListener('change', function(e) {
        if (e.target.closest('.scroll-row') || e.target.closest('.card') || e.target.closest('.sidebar')) {
          saveScrollPosition();
          setTimeout(restoreScrollPosition, 0);
          setTimeout(restoreScrollPosition, 50);
          setTimeout(restoreScrollPosition, 150);
        }
      }, true);

      document.addEventListener('click', function(e) {
        if (e.target.closest('.btn')) {
          saveScrollPosition();
          setTimeout(restoreScrollPosition, 0);
          setTimeout(restoreScrollPosition, 50);
          setTimeout(restoreScrollPosition, 150);
        }
      }, true);

      if (window.Shiny) {
        Shiny.addCustomMessageHandler('restore_scroll_rows', function(_) {
          setTimeout(restoreScrollPosition, 0);
          setTimeout(restoreScrollPosition, 50);
          setTimeout(restoreScrollPosition, 150);
        });
        var _computeTimeout = null;
        Shiny.addCustomMessageHandler('show_computing_overlay', function(msg) {
          var el = document.getElementById('computing-overlay');
          document.getElementById('computing-title-text').textContent = msg.title || 'Computing...';
          document.getElementById('computing-sub-text').textContent = msg.sub || '';
          var bar = document.getElementById('computing-progress-bar');
          var step = document.getElementById('computing-step-text');
          if (msg.progress !== undefined) {
            bar.classList.remove('indeterminate');
            bar.style.width = Math.round(msg.progress * 100) + '%';
          } else {
            bar.classList.add('indeterminate');
            bar.style.width = '40%';
          }
          step.textContent = msg.step || '';
          el.classList.add('active');
          if (_computeTimeout) clearTimeout(_computeTimeout);
          _computeTimeout = setTimeout(function() {
            step.textContent = 'Taking longer than expected — you can still wait or reload the page.';
          }, 90000);
        });
        Shiny.addCustomMessageHandler('hide_computing_overlay', function(msg) {
          document.getElementById('computing-overlay').classList.remove('active');
          if (_computeTimeout) { clearTimeout(_computeTimeout); _computeTimeout = null; }
        });
        Shiny.addCustomMessageHandler('shake_input', function(msg) {
          var el = document.getElementById(msg.id);
          if (!el) return;
          el.classList.remove('tau-shake');
          void el.offsetWidth;
          el.classList.add('tau-shake');
          el.addEventListener('animationend', function() { el.classList.remove('tau-shake'); }, { once: true });
        });

  // Power <-> support wording: the server sends support = TRUE as soon as an
  // assumed theta lies outside H_A; the labels of the two mode tabs, the two
  // plot buttons and the target field follow, like the labels in the results.
  Shiny.addCustomMessageHandler('power_wording', function(msg) {
    var sels = ['a[data-value=power_analysis]', 'a[data-value=sample_size]',
                '#show_all_plots', '#show_heatmap', 'label[for=nf_target]'];
    sels.forEach(function(sel) {
      var el = document.querySelector(sel);
      if (!el) return;
      var walker = document.createTreeWalker(el, NodeFilter.SHOW_TEXT, null);
      var n;
      while ((n = walker.nextNode())) {
        n.nodeValue = msg.support
          ? n.nodeValue.replace(/Power/g, 'Support').replace(/power/g, 'support')
          : n.nodeValue.replace(/Support/g, 'Power').replace(/support/g, 'power');
      }
    });
  });
      }

      // Startup: the computing-overlay is shown active by default (see its
      // HTML below) so it covers the very first paint too; hide it once the
      // app's first render has fully settled (Shiny goes idle after the
      // initial reactive flush), so the user never sees a half-built page.
      (function() {
        var hidden = false;
        function hideStartupOverlay() {
          if (hidden) return;
          hidden = true;
          var el = document.getElementById('computing-overlay');
          if (el) el.classList.remove('active');
          if (window.parent && window.parent !== window) {
            window.parent.postMessage({ type: 'manypred-app-loaded' }, '*');
          }
        }
        $(document).one('shiny:idle', hideStartupOverlay);
        setTimeout(hideStartupOverlay, 20000);  // safety net if shiny:idle never fires
      })();

// The 'This prediction alone' sections: opening or closing one does the same for all
// cards (also for cards that are rendered later).
(function() {
  var state = false;
  function apply() {
    document.querySelectorAll('details.card-details').forEach(function(d) {
      if (d.open !== state) d.open = state;
    });
  }
  document.addEventListener('toggle', function(e) {
    var d = e.target;
    if (!d || !d.classList || !d.classList.contains('card-details')) return;
    state = d.open;
    apply();
  }, true);
  new MutationObserver(function(muts) {
    for (var i = 0; i < muts.length; i++) {
      for (var j = 0; j < muts[i].addedNodes.length; j++) {
        var n = muts[i].addedNodes[j];
        if (n.nodeType === 1 && ((n.matches && n.matches('details.card-details')) || n.querySelector('details.card-details'))) { apply(); return; }
      }
    }
  }).observe(document.documentElement, { childList: true, subtree: true });  // not document.body: this script may run in the head
})();


            Shiny.addCustomMessageHandler('update_sim_progress', function(data) {
        var bar = document.getElementById('sim_progress_bar');
        var txt = document.getElementById('sim_status_text');
        if (bar) bar.style.width = (data.value * 100) + '%';
        if (txt && data.text) txt.textContent = data.text;
      });

    ")),
  ),


  # ---------- Easter egg: cursor party trail after confetti ----------
  tags$style(HTML("
@keyframes egg-sparkle-fade {
  from { opacity: 0.9; transform: scale(1); }
  to   { opacity: 0;   transform: scale(0); }
}
.egg-trail-dot {
  position: fixed;
  border-radius: 50%;
  pointer-events: none;
  z-index: 99999;
  animation: egg-sparkle-fade 0.7s ease-out forwards;
}
.tau-shake {
  animation: tau-shake 0.45s ease;
}
@keyframes tau-shake {
  0%,100% { transform: translateX(0); }
  15%      { transform: translateX(-6px); }
  35%      { transform: translateX(6px); }
  55%      { transform: translateX(-5px); }
  75%      { transform: translateX(4px); }
}
.card-details > summary { cursor: pointer; }
.card-details:not([open]) > summary { margin-bottom: 0; }

/* compact result header */
.dashboard-header { padding: 0.65rem 0.9rem 0.6rem 0.9rem; margin-bottom: 0.6rem; }
.dashboard-title { font-size: 1.05rem; }
.dashboard-subtitle { font-size: 0.8rem; margin-bottom: 0.5rem; }
.summary-strip { grid-template-columns: repeat(auto-fit, minmax(90px, 1fr)); gap: 0.4rem; }
.summary-pill { padding: 0.3rem 0.6rem; }
.summary-pill-label { margin-bottom: 0; }
.summary-pill-value { font-size: 0.9rem; }
.results-empty-state { padding: 10px 14px; }
.tab-content > .tab-pane { padding-top: 8px; }
.power-controls { margin-bottom: 6px; }

.sr-only {
  position: absolute;
  width: 1px; height: 1px;
  padding: 0; margin: -1px;
  overflow: hidden;
  clip: rect(0,0,0,0);
  white-space: nowrap;
  border: 0;
}
@media (prefers-reduced-motion: reduce) {
  *, *::before, *::after {
    animation-duration: 0.01ms !important;
    animation-iteration-count: 1 !important;
    transition-duration: 0.01ms !important;
    scroll-behavior: auto !important;
  }
}
.tau-ghost {
  position: fixed;
  font-size: 0.75rem;
  color: #9f1239;
  font-style: italic;
  pointer-events: none;
  white-space: nowrap;
  z-index: 10000;
  opacity: 0;
  transition: opacity 0.25s;
  background: #fff1f2;
  border: 1px solid #fda4af;
  border-radius: 6px;
  padding: 5px 12px;
  box-shadow: 0 2px 10px rgba(0,0,0,0.15);
}
.tau-ghost.tau-ghost-show { opacity: 1; }
  ")),
  tags$script(HTML("
(function() {
  var TRAIL_COLORS = ['#f43f5e','#fb923c','#facc15','#4ade80','#38bdf8','#818cf8','#e879f9'];
  var trailActive = false, trailTimer;

  // expose activateTrail so dismiss() can call it
  window._eggActivateTrail = function() {
    if (trailActive) return;
    trailActive = true;
    clearTimeout(trailTimer);
    trailTimer = setTimeout(function() { trailActive = false; }, 30000);
  };

  document.addEventListener('mousemove', function(e) {
    if (!trailActive) return;
    var dot = document.createElement('div');
    dot.className = 'egg-trail-dot';
    var size = 5 + Math.random() * 7;
    dot.style.cssText = [
      'width:' + size + 'px',
      'height:' + size + 'px',
      'left:' + (e.clientX - size/2) + 'px',
      'top:' + (e.clientY - size/2) + 'px',
      'background:' + TRAIL_COLORS[Math.floor(Math.random()*TRAIL_COLORS.length)]
    ].join(';');
    document.body.appendChild(dot);
    setTimeout(function() { dot.remove(); }, 750);
  });

  // --- tau shake ---

  var shakeRules = [
    { id: 'bf_threshold', check: function(v) { return v < 1; },
      msg: 'τ < 1 means evidence against Hₐ — try 3, 6, or 10' },
    { id: 'n_cols', check: function(v) { return v < 1 || !Number.isInteger(v); },
      msg: 'Number of predictions must be a whole number ≥ 1' },
    { id: 'n_rows', check: function(v) { return v < 1 || !Number.isInteger(v); },
      msg: 'Number of scenarios must be a whole number ≥ 1' },
    { id: 'alpha', check: function(v) { return v <= 0 || v >= 1; },
      msg: 'α must be between 0 and 1 (e.g. 0.05)' },
    { pattern: /^hyp_h1_ref_\\d+$/, check: function(v) { return v < -1 || v > 1; },
      msg: 'Boundary δ₀ must be between −1 and 1' },
    { pattern: /^hyp_p_ctrl_\\d+$/, check: function(v) { return v < 0 || v > 1; },
      msg: 'Control θ must be between 0 and 1' },
    { pattern: /^hyp_p_exp_\\d+$/, check: function(v) { return v < 0 || v > 1; },
      msg: 'Treatment θ must be between 0 and 1' },
    { id: 'set_all_p_ctrl', check: function(v) { return v < 0 || v > 1; },
      msg: 'Control θ must be between 0 and 1' },
    { id: 'set_all_p_exp', check: function(v) { return v < 0 || v > 1; },
      msg: 'Treatment θ must be between 0 and 1' },
    { id: 'set_all_h1_ref', check: function(v) { return v < -1 || v > 1; },
      msg: 'Boundary δ₀ must be between −1 and 1' }
  ];
  var ghosts = {};
  function getGhost(rule) {
    if (ghosts[rule.id]) return ghosts[rule.id];
    var g = document.createElement('div');
    g.className = 'tau-ghost';
    g.textContent = rule.msg;
    document.body.appendChild(g);
    ghosts[rule.id] = g;
    return g;
  }
  function positionGhostFor(el, g) {
    var r = el.getBoundingClientRect();
    g.style.top  = (r.bottom + 6) + 'px';
    g.style.left = r.left + 'px';
  }
  document.addEventListener('change', function(e) {
    var el = e.target;
    if (!el) return;
    var rule = shakeRules.find(function(r) {
      return r.id ? r.id === el.id : (r.pattern && r.pattern.test(el.id));
    });
    if (!rule) return;
    var v = parseFloat(el.value);
    if (isNaN(v) || !rule.check(v)) {
      var existing = ghosts[rule.id];
      if (existing) existing.classList.remove('tau-ghost-show');
      return;
    }
    el.classList.remove('tau-shake');
    void el.offsetWidth;
    el.classList.add('tau-shake');
    var g = getGhost(rule);
    positionGhostFor(el, g);
    g.classList.add('tau-ghost-show');
    setTimeout(function() {
      el.classList.remove('tau-shake');
      g.classList.remove('tau-ghost-show');
    }, 3500);
  });
})();
  ")),

  # ---------- Easter eggs ----------
  tags$script(HTML("
(function() {
  // Easter egg: triple-click version badge → toast
  var clicks = 0, clickTimer;
  document.addEventListener('click', function(e) {
    if (e.target && e.target.closest && e.target.closest('.app-version')) {
      clicks++;
      clearTimeout(clickTimer);
      clickTimer = setTimeout(function() { clicks = 0; }, 700);
      if (clicks >= 3) {
        clicks = 0;

        var oldT = document.getElementById('easter-toast');
        if (oldT) oldT.remove();
        var oldO = document.getElementById('easter-egg-overlay');
        if (oldO) oldO.remove();
        var overlay = document.createElement('canvas');
        overlay.id = 'easter-egg-overlay';
        overlay.style.cssText = 'position:fixed;inset:0;width:100%;height:100%;z-index:9998;opacity:0;transition:opacity 0.35s;pointer-events:none;';
        document.body.appendChild(overlay);
        overlay.addEventListener('click', function() { dismiss(); });

var ctx = overlay.getContext('2d');
        var W = overlay.width  = window.innerWidth;
        var H = overlay.height = window.innerHeight;
        var CX = W/2, CY = H/2;
        var COLORS = ['#f43f5e','#fb923c','#facc15','#4ade80','#38bdf8','#818cf8','#e879f9','#ff6b6b','#ffd93d','#6bcb77','#4d96ff'];

        function makeFlake() {
          return {
            x: Math.random() * W,
            y: -(10 + Math.random() * H * 1.6),
            r: 5 + Math.random() * 8,
            color: COLORS[Math.floor(Math.random() * COLORS.length)],
            vx: (Math.random() - 0.5) * 1.5,
            vy: 7 + Math.random() * 8,
            angle: Math.random() * Math.PI * 2,
            spin: (Math.random() < 0.5 ? 1 : -1) * (0.04 + Math.random() * 0.09),
            wobble: Math.random() * Math.PI * 2,
            wobbleSpeed: 0.03 + Math.random() * 0.04,
            alpha: 1
          };
        }

        var pieces = [];
        for (var i = 0; i < 400; i++) pieces.push(makeFlake());

        var sparkles = [];
        function onMouseMove(e) {
          for (var s = 0; s < 4; s++) {
            sparkles.push({
              x: e.clientX + (Math.random()-0.5)*12,
              y: e.clientY + (Math.random()-0.5)*12,
              r: 2 + Math.random()*4,
              color: COLORS[Math.floor(Math.random()*COLORS.length)],
              life: 1.0
            });
          }
        }
        window.addEventListener('mousemove', onMouseMove);

        var vortexActive = false;
        var bgAlpha = 0.42;

        var stormTimer = setTimeout(function() {
          vortexActive = true;
          // card spins and shrinks to nothing
          if (t && t.style) {
            t.style.transition = 'transform 0.8s cubic-bezier(0.6,0,1,1), opacity 0.5s 0.3s';
            t.style.transform = 'translate(-50%,-50%) scale(0) rotate(480deg)';
            t.style.opacity = '0';
          }
          // spawn burst pieces from card center that also get caught in vortex
          for (var ei = 0; ei < 50; ei++) {
            var f = makeFlake();
            var ba = Math.random() * Math.PI * 2;
            var spd = 3 + Math.random() * 8;
            f.x = CX + (Math.random()-0.5)*340;
            f.y = CY + (Math.random()-0.5)*180;
            f.vx = Math.cos(ba)*spd;
            f.vy = Math.sin(ba)*spd;
            pieces.push(f);
          }
          // after vortex clears, fade bg then dismiss
          setTimeout(function() {
            var fadeStart = performance.now();
            var fadeDur = 1000;
            function fadeBg(now) {
              var p2 = Math.min((now - fadeStart) / fadeDur, 1);
              bgAlpha = 0.42 * (1 - p2);
              if (p2 < 1) requestAnimationFrame(fadeBg);
              else dismiss();
            }
            requestAnimationFrame(fadeBg);
          }, 2400);
        }, 6500);

        var animId;
        function frame() {
          ctx.clearRect(0, 0, W, H);
          ctx.fillStyle = 'rgba(0,0,0,' + bgAlpha + ')';
          ctx.fillRect(0, 0, W, H);

          for (var si = sparkles.length-1; si >= 0; si--) {
            var sp = sparkles[si];
            sp.life -= 0.055;
            if (sp.life <= 0) { sparkles.splice(si, 1); continue; }
            ctx.save();
            ctx.globalAlpha = sp.life;
            ctx.fillStyle = sp.color;
            ctx.beginPath();
            ctx.arc(sp.x, sp.y, sp.r*sp.life, 0, Math.PI*2);
            ctx.fill();
            ctx.restore();
          }

          for (var pi = pieces.length-1; pi >= 0; pi--) {
            var p = pieces[pi];

            if (vortexActive) {
              var dx = CX - p.x, dy = CY - p.y;
              var dist = Math.sqrt(dx*dx + dy*dy) || 1;
              // pull inward + tangential swirl
              var pull = 0.20 + (1 - Math.min(dist, 500)/500) * 0.45;
              var swirl = 0.14;
              p.vx += (dx/dist)*pull + (-dy/dist)*swirl;
              p.vy += (dy/dist)*pull + ( dx/dist)*swirl;
              p.vx *= 0.90; p.vy *= 0.90;
              p.spin *= 1.07;
              // fade as pieces approach center
              p.alpha = Math.min(1, dist / 100);
              if (dist < 15) { pieces.splice(pi, 1); continue; }
            } else {
              p.wobble += p.wobbleSpeed;
              p.vx += Math.sin(p.wobble) * 0.04;
              p.x += p.vx;
              p.y += p.vy;
              // recycle back to top — no piling
              if (p.y > H + 24) {
                p.x = Math.random() * W;
                p.y = -20;
                p.color = COLORS[Math.floor(Math.random()*COLORS.length)];
                p.vx = (Math.random()-0.5)*1.5;
                p.vy = 7 + Math.random()*8;
              }
            }

            if (vortexActive) { p.x += p.vx; p.y += p.vy; }
            p.angle += p.spin;

            ctx.save();
            ctx.translate(p.x, p.y);
            ctx.rotate(p.angle);
            ctx.globalAlpha = 0.92 * p.alpha;
            ctx.fillStyle = p.color;
            ctx.font = 'bold ' + (p.r * 3.5) + 'px sans-serif';
            ctx.textAlign = 'center';
            ctx.textBaseline = 'middle';
            ctx.fillText('Power', 0, 0);
            ctx.restore();
          }

          animId = requestAnimationFrame(frame);
        }
        overlay.style.pointerEvents = 'auto';
        frame();
        var t = document.createElement('div');
        var quotes = [
          { text: 'We are never ever ever running an underpowered study.', author: 'Taylor', emoji: '🍦' },
          { text: 'All models are wrong, but some are useful.', author: 'George E.P. Box', emoji: '📦' },
          { text: 'The best thing about being a statistician is that you get to play in everyone&#39;s backyard.', author: 'John Tukey', emoji: '📊' },
          { text: 'An approximate answer to the right question is worth a great deal more than a precise answer to the wrong question.', author: 'John Tukey', emoji: '📊' },
          { text: 'To call in the statistician after the experiment is done may be no more than asking him to perform a post-mortem examination.', author: 'R.A. Fisher', emoji: '🔬' },
          { text: 'Statistics is the grammar of science.', author: 'Karl Pearson', emoji: '📖' },
          { text: 'The most exciting phrase in science is not &ldquo;Eureka!&rdquo; but &ldquo;That&#39;s funny&hellip;&rdquo;', author: 'Isaac Asimov', emoji: '🤔' },
          { text: 'The criterion of the scientific status of a theory is its falsifiability, or refutability, or testability.', author: 'Karl Popper', emoji: '🧪' },
          { text: 'Absence of evidence is not evidence of absence.', author: 'Carl Sagan', emoji: '🔭' },
          { text: 'It doesn&#39;t matter how beautiful your theory is — if it doesn&#39;t agree with experiment, it&#39;s wrong.', author: 'Richard Feynman', emoji: '⚡' },
          { text: 'The first principle is that you must not fool yourself — and you are the easiest person to fool.', author: 'Richard Feynman', emoji: '🪞' },
          { text: 'There is nothing so practical as a good theory.', author: 'Kurt Lewin', emoji: '💡' },
          { text: 'A theory is the more impressive the greater the simplicity of its premises, the more different kinds of things it relates, and the more extended its area of applicability.', author: 'Albert Einstein', emoji: '✨' },
          { text: 'If I have seen further it is by standing on the shoulders of giants.', author: 'Isaac Newton', emoji: '🔭' },
          { text: 'The unexamined life is not worth living.', author: 'Socrates', emoji: '🏛️' },
          { text: 'I think, therefore I am.', author: 'René Descartes', emoji: '🧠' },
          { text: 'Whereof one cannot speak, thereof one must be silent.', author: 'Ludwig Wittgenstein', emoji: '🤫' },
          { text: 'The purpose of computing is insight, not numbers.', author: 'Richard Hamming', emoji: '💻' },
          { text: 'Probability theory is nothing but common sense reduced to calculation.', author: 'Pierre-Simon Laplace', emoji: '🎲' },
          { text: 'Probability does not exist.', author: 'Bruno de Finetti', emoji: '🎲' },
          { text: 'It is a capital mistake to theorize before one has data.', author: 'Arthur Conan Doyle', emoji: '🔍' },
          { text: 'The great tragedy of science — the slaying of a beautiful hypothesis by an ugly fact.', author: 'T.H. Huxley', emoji: '💀' },
          { text: 'If a man will begin with certainties, he shall end in doubts; but if he will be content to begin with doubts, he shall end in certainties.', author: 'Francis Bacon', emoji: '🌀' },
          { text: 'Doubt is not a pleasant condition, but certainty is absurd.', author: 'Voltaire', emoji: '🤨' },
          { text: 'The truth is rarely pure and never simple.', author: 'Oscar Wilde', emoji: '🌹' },
          { text: 'Extraordinary claims require extraordinary evidence.', author: 'Carl Sagan', emoji: '🌌' },
          { text: 'Entities should not be multiplied without necessity.', author: 'William of Ockham', emoji: '✂️' },
          { text: 'Measure what is measurable, and make measurable what is not so.', author: 'Galileo Galilei', emoji: '📏' },
          { text: 'Great spirits have always encountered violent opposition from mediocre minds.', author: 'Albert Einstein', emoji: '💫' }
        ];
        var q = quotes[Math.floor(Math.random() * quotes.length)];
        t.id = 'easter-toast';
        t.innerHTML = q.emoji + ' <em>&ldquo;' + q.text + '&rdquo;</em><br><small style=\"opacity:0.75;\">— ' + q.author + '</small>';
        document.body.appendChild(t);
        function dismiss() {
          clearTimeout(stormTimer);
          window.removeEventListener('mousemove', onMouseMove);
          overlay.style.opacity = '0';
          t.classList.remove('swiftie-toast-show');
          cancelAnimationFrame(animId);
          setTimeout(function() { t.remove(); overlay.remove(); }, 400);
          if (window._eggActivateTrail) window._eggActivateTrail();
        }
        t.addEventListener('click', function() { dismiss(); });
        setTimeout(function() {
          overlay.style.opacity = '1';
          t.classList.add('swiftie-toast-show');
        }, 10);
      }
    }
  });

})();
  ")),

  # ── JS: keep derived H₀ displays in sync with H<sub>A</sub> inputs and h1_wiggle ────────
  tags$script(HTML("
    (function() {
      // H0 = theta_0 = same reference as Ha input (epsilon is transparent)
      function fmtH0Ref(h1ref, wiggle, h1rel) {
        var h0ref = h1ref;   // H0: theta <= theta_0 (same value as Ha input)
        function sig4(x) { return parseFloat(x.toPrecision(4)); }
        if (h0ref === 0) return '0';
        var ax = Math.abs(h0ref);
        if (ax >= 0.001 && ax < 10000) return String(sig4(h0ref));
        var s = h0ref.toExponential(2).split('e');
        var mant = parseFloat(parseFloat(s[0]).toPrecision(3));
        var exp  = parseInt(s[1], 10);
        if (Math.abs(mant) === 1) return (h0ref < 0 ? '−' : '') + '10^' + exp;
        return String(mant) + '×10^' + exp;
      }
      // Computed Ha boundary: theta_0 +/- epsilon (shown as green pill)
      function fmtH1Computed(h1ref, wiggle, h1rel) {
        var sep     = (h1rel === '≥') ? wiggle : -wiggle;
        // Clamp computed value to valid range for differences [-1, 1]
        var h1comp  = Math.max(-1, Math.min(1, h1ref + sep));
        sep     = h1comp - h1ref;   // recalc sep after clamping
        var absSep  = Math.abs(sep);
        var sepSign = sep >= 0 ? '+' : '−';
        if (absSep <= 0) {
          if (h1ref === 0) return '0';
          var ax = Math.abs(h1ref);
          if (ax >= 0.001 && ax < 10000) return String(parseFloat(h1ref.toPrecision(4)));
          var s2 = h1ref.toExponential(2).split('e');
          var m2 = parseFloat(parseFloat(s2[0]).toPrecision(3));
          var e2 = parseInt(s2[1], 10);
          return Math.abs(m2) === 1 ? (h1ref < 0 ? '−' : '') + '10^' + e2 : String(m2) + '×' + '10^' + e2;
        }
        var sepStr;
        if (absSep >= 0.001) {
          sepStr = String(parseFloat(absSep.toPrecision(3)));
        } else {
          var sv = absSep.toExponential(2).split('e');
          var sm = parseFloat(parseFloat(sv[0]).toPrecision(3));
          var se = parseInt(sv[1], 10);
          sepStr = Math.abs(sm) === 1 ? '10^' + se : String(sm) + '×' + '10^' + se;
        }
        return String(parseFloat(h1ref.toPrecision(4))) + sepSign + sepStr;
      }
      function updateH0Displays() {
        var wiggle = parseFloat($('#h1_wiggle').val()) || 0;
        // Card displays
        $('select[id^=\"cell_\"][id$=\"_h1_relation\"]').each(function() {
          var prefix = this.id.replace('_h1_relation', '');
          var h1rel  = this.value;
          var h0rel  = (h1rel === '≥') ? '≤' : '≥';
          var h1ref  = parseFloat($('#' + prefix + '_h1_ref').val()) || 0;
          var relD  = document.getElementById(prefix + '_h0_rel_disp');
          var refD  = document.getElementById(prefix + '_h0_ref_disp');
          var compD = document.getElementById(prefix + '_h1_computed_disp');
          if (relD)  relD.textContent  = h0rel;
          if (refD)  refD.value        = fmtH0Ref(h1ref, wiggle, h1rel);
          if (compD) compD.textContent = fmtH1Computed(h1ref, wiggle, h1rel);
        });
        // Sidebar displays
        var sbH1rel = $('#set_all_h1_relation').val() || '≥';
        var sbH0rel = (sbH1rel === '≥') ? '≤' : '≥';
        var sbH1ref = parseFloat($('#set_all_h1_ref').val()) || 0;
        var sbRelD  = document.getElementById('set_all_h0_rel_disp');
        var sbRefD  = document.getElementById('set_all_h0_ref_disp');
        var sbCompD = document.getElementById('set_all_h1_computed_disp');
        if (sbRelD)  sbRelD.textContent  = sbH0rel;
        if (sbRefD)  sbRefD.value        = fmtH0Ref(sbH1ref, wiggle, sbH1rel);
        if (sbCompD) sbCompD.textContent = fmtH1Computed(sbH1ref, wiggle, sbH1rel);
      }
      $(document).on('change input',
        'select[id^=\"cell_\"][id$=\"_h1_relation\"], input[id^=\"cell_\"][id$=\"_h1_ref\"], #h1_wiggle, #set_all_h1_relation, #set_all_h1_ref',
        function() { setTimeout(updateH0Displays, 0); });
      var _renderHideTimer = null;
      $(document).on('shiny:value', function(e) {
        if (typeof e.name !== 'string') return;
        if (e.name === 'hypotheses_tab_ui' || e.name.indexOf('card_row_') === 0 || e.name === 'card_grid') {
          setTimeout(updateH0Displays, 50);
        }
        if (e.name.indexOf('card_row_') === 0) {
          clearTimeout(_renderHideTimer);
          _renderHideTimer = setTimeout(function() {
            document.getElementById('computing-overlay').classList.remove('active');
          }, 150);
        }
      });
      $(document).ready(function() { setTimeout(updateH0Displays, 200); });

      // ── N-finder: live H₀/H<sub>A</sub> display updates ──────────────────────────────
      (function() {
        function nfFmtSep(x) {
          if (x <= 0) return '0';
          if (x >= 0.001) return String(parseFloat(x.toPrecision(3)));
          var s = x.toExponential(2);
          var parts = s.split('e');
          var mant = parseFloat(parseFloat(parts[0]).toPrecision(3));
          var exp  = parseInt(parts[1], 10);
          return Math.abs(mant) === 1 ? '10^' + exp : String(mant) + '×10^' + exp;
        }
        function nfFmtComp(h1ref, minSep, h1rel) {
          var sep    = (h1rel === '≥') ? minSep : -minSep;
          var h1comp = Math.max(-1, Math.min(1, h1ref + sep));
          var actSep = h1comp - h1ref;
          var absSep = Math.abs(actSep);
          var sepSign = actSep >= 0 ? '+' : '−';
          if (absSep <= 0) {
            if (h1ref === 0) return '0';
            var ax = Math.abs(h1ref);
            if (ax >= 0.001 && ax < 10000) return String(parseFloat(h1ref.toPrecision(4)));
            var s2 = h1ref.toExponential(2).split('e');
            return String(parseFloat(parseFloat(s2[0]).toPrecision(3))) + '×10^' + parseInt(s2[1], 10);
          }
          var sepStr;
          if (absSep >= 0.001) { sepStr = String(parseFloat(absSep.toPrecision(3))); }
          else {
            var sv = absSep.toExponential(2).split('e');
            var sm = parseFloat(parseFloat(sv[0]).toPrecision(3));
            var se = parseInt(sv[1], 10);
            sepStr = Math.abs(sm) === 1 ? '10^' + se : String(sm) + '×10^' + se;
          }
          return String(parseFloat(h1ref.toPrecision(4))) + sepSign + sepStr;
        }
        function nfFmtRef(h0ref, h1ref) {
          var sep = h1ref - h0ref;
          var absSep = Math.abs(sep);
          var sepSign = sep >= 0 ? '+' : '−';
          if (absSep > 0 && (parseFloat(h1ref.toPrecision(4)) === parseFloat(h0ref.toPrecision(4)) || h1ref === 0)) {
            return String(parseFloat(h1ref.toPrecision(4))) + sepSign + nfFmtSep(absSep);
          }
          if (h0ref === 0) return '0';
          var absH0 = Math.abs(h0ref);
          if (absH0 >= 0.001 && absH0 < 10000) return String(parseFloat(h0ref.toPrecision(4)));
          var exp = Math.floor(Math.log10(absH0));
          var mant = parseFloat((h0ref / Math.pow(10, exp)).toPrecision(3));
          return Math.abs(mant) === 1 ? (h0ref < 0 ? '−' : '') + '10^' + exp : String(mant) + '×10^' + exp;
        }
        function nfUpdateH0Refs() {
          var minSep = parseFloat($('#nf_min_sep').val()) || 0;
          $('select[id^=\"nf_h1_rel_\"]').each(function() {
            var i = this.id.replace('nf_h1_rel_', '');
            var h1rel = this.value;
            var h0rel = (h1rel === '≥') ? '≤' : '≥';
            var h1ref = parseFloat($('#nf_h1_ref_' + i).val()) || 0;
            var lbl = document.getElementById('nf_h0_rel_lbl_' + i);
            if (lbl) lbl.textContent = h0rel;
            var h0ref = h1ref;
            var disp = document.getElementById('nf_h0ref_disp_' + i);
            if (disp) disp.value = nfFmtRef(h0ref, h1ref);
            var compD = document.getElementById('nf_h1_comp_disp_' + i);
            if (compD) compD.textContent = nfFmtComp(h1ref, minSep, h1rel);
          });
        }
        $(document).on('change input',
          'select[id^=\"nf_h1_rel_\"], input[id^=\"nf_h1_ref_\"], #nf_min_sep',
          nfUpdateH0Refs);
        $(document).on('shiny:value', function(e) {
          if (e.name === 'nf_params_summary') setTimeout(nfUpdateH0Refs, 30);
        });
      })();
    })();
  ")),


  tags$div(id = "computing-overlay", class = "active",
    tags$div(class = "computing-card", role = "status", `aria-live` = "polite", `aria-atomic` = "false",
      tags$div(class = "computing-ring", `aria-hidden` = "true"),
      tags$div(class = "computing-title", id = "computing-title-text", "Loading app..."),
      tags$div(class = "computing-sub",   id = "computing-sub-text",   "Please wait while everything renders."),
      tags$div(class = "computing-progress-wrap",
        tags$div(id = "computing-progress-bar", class = "computing-progress-bar", style = "width:0%")
      ),
      tags$div(class = "computing-step", id = "computing-step-text", "")
    )
  ),

  navset_tab(
    id = "main_tabs",

    # ── Hypotheses (first / default tab) ─────────────────────────────────
    nav_panel(
      title = tagList(icon("list-check"), " Predictions and assumptions"),
      value = "hypotheses",
      div(class = "hyp-tab-shell",
        tab_header("Predictions and assumptions: One-sided hypotheses about two groups", "Define the hypotheses of each prediction and the parameter values assumed when computing power or support."),
        div(class = "hyp-table-box",
          uiOutput("hypotheses_tab_ui")
        )
      )
    ),

    # ── Power (given sample size) ─────────────────────────────────────────
    nav_panel(
      title = tagList(icon("bolt"), " Power (given sample size)"),
      value = "power_analysis",
      uiOutput("card_grid_header"),
      div(class = "power-controls",
        div(class = "power-controls-row1",
          div(class = "compute-dock",
            actionButton("simulate_data", tagList(icon("bolt"), " Compute results"),
                                   class = "btn btn-primary btn-sm sidebar-btn-primary", style = "width:auto; white-space:nowrap;"),
            div(id = "dock_after", class = "dock-after",
            actionButton("show_all_plots", tagList(icon("chart-line"), " Power curves"), class = "btn btn-outline-secondary btn-sm dock-btn"),
            actionButton("show_heatmap", tagList(icon("th"), " Power heatmap"), class = "btn btn-outline-secondary btn-sm dock-btn"),
            downloadButton("download_results", "Save CSV", class = "btn btn-outline-secondary btn-sm dock-btn"),
            downloadButton("download_results_docx", "Save PDF + LaTeX", class = "btn btn-outline-secondary btn-sm dock-btn")
            )
          ),
          shinyjs::hidden(div(id = "stale_warning",
            style = "display:flex; align-items:center; gap:4px; font-size:11px; color:#78350f; white-space:nowrap; padding:4px 8px; background:#fffbeb; border:1px solid #fde68a; border-radius:6px; animation:blink5 2.5s step-start 1 forwards;",
            icon("triangle-exclamation"), "Outdated — recompute"))
        ),
        div(class = "power-controls-row2 power-options-line",
          div(class = "scenarios-inline",
            numericInput("n_rows", NULL, value = 1, min = 1, max = 30, width = "55px"),
            tags$span("scenarios")
          ),
          tags$div(class = "btn-sep"),
          uiOutput("pa_criterion_ui", inline = TRUE)
        )
      ),
      uiOutput("card_grid")
    ),
    nav_panel(
      title = tagList(icon("users"), " Sample size (given power)"),
      value = "sample_size",
      uiOutput("nf_header"),
      div(class = "power-controls-row2 power-options-line", style = "margin-bottom:8px;",
        actionButton("nf_run", tagList(icon("bolt"), " Compute results"),
                     class = "btn btn-primary btn-sm sidebar-btn-primary", style = "width:auto; white-space:nowrap;"),
        shinyjs::hidden(div(id = "nf_stale_warning",
          style = "display:flex; align-items:center; gap:4px; font-size:11px; color:#78350f; white-space:nowrap; padding:4px 8px; background:#fffbeb; border:1px solid #fde68a; border-radius:6px; animation:blink5 2.5s step-start 1 forwards;",
          icon("triangle-exclamation"), "Outdated — recompute")),
        tags$div(class = "btn-sep"),
        numericInput("nf_target", "Target power",    value = 0.8,  min = 0.01, max = 0.9999, step = 0.01, width = "auto"),
        numericInput("nf_max_n",  "Max N to search", value = 5000, min = 10,   step = 10,    width = "auto"),
        tags$div(class = "btn-sep"),
        uiOutput("nf_criterion_ui", inline = TRUE)
      ),
      div(style = "max-width:860px;",
        uiOutput("nf_result")
      )
    ),
    nav_panel(
      title = tagList(icon("triangle-exclamation"), " Violated predictions"),
      value = "violations",
      tab_header("Violated predictions: One-sided hypotheses about two proportions",
                 "How do the joint Bayes factor and the frequentist test react when some predictions are violated?"),
      div(style = "max-width:1100px;",
        div(class = "vi-group",
          div(class = "vi-group-title", "Fixed in every scenario"),
          div(class = "vi-grid",
            numericInput("vi_k", tags$span(title = "One number: all scenarios use the same number of joint predictions", "Predictions k (one number)"), value = 30, min = 2, max = 60, step = 1),
            numericInput("vi_theta_c", HTML("True &theta; of control group"), value = 0.5, min = 0.001, max = 0.999, step = 0.01),
            numericInput("vi_theta_a", HTML("True &theta; of treatment group in correct predictions"), value = 0.6, min = 0.001, max = 0.999, step = 0.01),
            numericInput("vi_delta0", HTML("Cutoff &delta;<sub>0</sub> (H<sub>A</sub>: &theta;<sub>t</sub> &minus; &theta;<sub>c</sub> &gt; &delta;<sub>0</sub>)"), value = 0, min = -0.99, max = 0.99, step = 0.01)
          )
        ),
        div(class = "vi-group vi-combo",
          div(class = "vi-group-title", HTML("Varied: <b>every combination</b> of the values you enter in these three fields is computed. Several values per field, separated by commas.")),
          div(class = "vi-grid vi-grid-combo",
            textInput("vi_m", tags$span(title = "One block per value", "Violated predictions m"), value = "3", placeholder = "e.g. 1, 3, 5"),
            span(class = "vi-times", "\u00d7"),
            textInput("vi_diff_v", tags$span(title = "One group of rows per value; all violated predictions share the value", HTML("True difference &theta;<sub>t</sub> &minus; &theta;<sub>c</sub> (violated)")), value = "0, -0.1, -0.2, -0.3", placeholder = "e.g. 0, -0.1"),
            span(class = "vi-times", "\u00d7"),
            textInput("vi_n", tags$span(title = "One row per value", "Sample size N per group"), value = "20, 100, 200, 500, 1000", placeholder = "e.g. 20, 100, 500")
          )
        ),
        uiOutput("vi_summary"),
        div(class = "vi-actions",
          conditionalPanel(condition = "output.vi_multi",
            div(class = "vi-opts",
              radioButtons("vi_layout", NULL, inline = TRUE, choices = c("One block per m" = "blocks", "All in one plot" = "one"), selected = "blocks"),
              conditionalPanel(condition = "input.vi_layout !== 'one'",
                radioButtons("vi_xscale", NULL, inline = TRUE, choices = c("Same scale in all blocks" = "same", "Scale each block separately" = "separate"), selected = "same")))),
          div(class = "compute-dock",
            actionButton("vi_run", tagList(icon("bolt"), " Compute results"),
                       class = "btn btn-primary btn-sm sidebar-btn-primary", style = "width:auto; white-space:nowrap;"),
            conditionalPanel(condition = "output.vi_has",
              downloadButton("vi_dl_pdf", "Save plot", class = "btn btn-outline-secondary btn-sm dock-btn")),
            conditionalPanel(condition = "output.vi_has",
              downloadButton("vi_dl_csv", "Save CSV", class = "btn btn-outline-secondary btn-sm dock-btn")))
        ),
        uiOutput("vi_note"),
        div(id = "vi_busy", class = "vi-busy", div(class = "vi-spin"), span(id = "vi_busy_txt", "Drawing \u2026")),
        tags$script(HTML("var viComputing = false; $(document).on('click', '#vi_run', function(){ viComputing = true; }).on('shiny:busy', function(){ $('#vi_busy_txt').text(viComputing ? 'Computing and drawing \u2026 this can take several seconds.' : 'Drawing \u2026'); $('#vi_busy').addClass('on'); }).on('shiny:idle', function(){ viComputing = false; $('#vi_busy').removeClass('on'); });")),
        plotlyOutput("vi_plotly", height = "auto"),
        uiOutput("vi_table_ui")
      )
    ),
    nav_panel(
      title = tagList(icon("microscope"), " Data analysis"),
      value = "data_analysis",
      tab_header("Data analysis: One-sided hypotheses about two groups", "Enter the observed data to compute the Bayes factors for each prediction."),
      div(
        class = "de-shell",
        div(
          class = "de-grid",
          div(
            class = "de-inputs card",
            div(class = "de-card-header", icon("pencil"), " Observed data"),
            div(class = "de-body", uiOutput("de_inputs_ui"))
          ),
          div(
            class = "de-result card",
            div(class = "de-card-header", icon("calculator"), " Bayes factors"),
            div(class = "de-body",
              div(style = "display:flex; flex-wrap:nowrap; align-items:flex-end; gap:16px; margin-bottom:8px;",
                div(style = "min-width:460px;",
                  radioButtons("de_sort_by", "Sort by:",
                    choiceNames  = list(
                      tags$span("Pred. #",       style = "font-size:12px;"),
                      tags$span("BF(H₀ vs UBM)", style = "font-size:12px;"),
                      tags$span(HTML("BF(H<sub>A</sub> vs UBM)"), style = "font-size:12px;"),
                      tags$span(HTML("BF(H<sub>A</sub> vs H<sub>0</sub>)"),  style = "font-size:12px;")
                    ),
                    choiceValues = list("pred", "h0", "ha", "ratio"),
                    selected = "pred", inline = TRUE)
                ),
                conditionalPanel(
                  condition = "input.de_sort_by !== 'pred'",
                  div(style = "min-width:200px;",
                    radioButtons("de_sort_dir", "Direction:",
                      choiceNames  = list(
                        tags$span("High to low", style = "font-size:12px;"),
                        tags$span("Low to high", style = "font-size:12px;")
                      ),
                      choiceValues = list("desc", "asc"),
                      selected = "desc", inline = TRUE)
                  )
                )
              ),
              uiOutput("de_results_ui")
            )
          )
        )
      )
    )
  ),
  tags$style(HTML("
.de-shell {
  padding: 1.2rem 0.2rem 0;
  max-width: 1100px;
}
.de-grid {
  display: grid;
  grid-template-columns: 380px 1fr;
  gap: 1rem;
  align-items: start;
}
.de-inputs, .de-result {
  border-radius: var(--radius) !important;
  border: 1px solid var(--line) !important;
  background: #fff;
  box-shadow: none !important;
  overflow: hidden;
}
.de-card-header {
  font-size: 0.82rem;
  font-weight: 700;
  color: var(--muted);
  text-transform: uppercase;
  letter-spacing: 0.07em;
  padding: 0.72rem 0.9rem;
  border-bottom: 1px solid var(--line);
  background: var(--neutral-soft, #f5f7f8);
}
.de-body {
  padding: 0.85rem 0.9rem;
}
.de-section-label {
  font-size: 0.68rem;
  font-weight: 700;
  text-transform: uppercase;
  letter-spacing: 0.08em;
  color: #334155;
  margin-bottom: 0.35rem;
}
.de-bf-table {
  width: 100%;
  border-collapse: separate;
  border-spacing: 0;
  border-radius: var(--radius-sm, 9px);
  overflow: hidden;
  border: 1px solid var(--line);
  font-size: 0.86rem;
}
.de-bf-table th {
  background: var(--neutral-soft, #f5f7f8);
  font-weight: 700;
  color: var(--muted);
  padding: 7px 10px;
  text-align: left;
}
.de-bf-table td {
  padding: 9px 10px;
  border-top: 1px solid var(--line-soft, #eef1f3);
  color: var(--text);
}
.de-bf-table td:first-child, .de-bf-table th:first-child {
  min-width: 70px;
  white-space: nowrap;
}
.de-bf-table .de-ha-row td {
  background: var(--teal-soft, #f0faf7);
  font-weight: 700;
  color: var(--teal-strong, #0a4f49);
}
.de-bf-table td:last-child {
  text-align: right;
  font-variant-numeric: tabular-nums;
  font-weight: 600;
}
.de-hyp-pill {
  display: inline-block;
  background: var(--teal-soft, #f0faf7);
  border: 1px solid var(--teal-line, #cfe9e2);
  border-radius: 6px;
  padding: 0.32rem 0.65rem;
  font-size: 0.78rem;
  color: var(--teal-strong, #0a4f49);
  font-family: monospace;
  margin-top: 0.5rem;
}
.de-global-box {
  padding: 0.6rem 0.75rem 0.6rem;
  background: var(--neutral-soft, #f5f7f8);
  border: 1px solid var(--line-soft, #eef1f3);
  border-radius: var(--radius-sm, 9px);
}
.de-global-fields {
  display: flex;
  align-items: flex-end;
  gap: 8px;
  flex-wrap: wrap;
  margin-bottom: 0.5rem;
}
.de-global-block {
  display: flex;
  flex-direction: column;
}
.de-apply-btn-wide {
  width: 100%;
  height: 32px;
}
/* per-prediction grid: label | succ_c | n_c | succ_t | n_t | Ha | boundary */
.de-pred-header-group,
.de-pred-header,
.de-pred-row {
  display: grid;
  grid-template-columns: 58px repeat(4, minmax(54px, 1fr)) minmax(50px, 58px) minmax(72px, 1.3fr);
  gap: 5px;
  align-items: center;
}
.de-pred-header-group span {
  font-size: 0.68rem;
  font-weight: 700;
  letter-spacing: 0.04em;
  color: #334155;
  text-align: center;
  padding-bottom: 1px;
}
.de-pred-header-group .de-group-label {
  border-bottom: 1px solid #cbd5e1;
  padding-bottom: 2px;
}
.de-pred-header span {
  white-space: nowrap;
  line-height: 1.2;
  text-align: center;
}
.de-pred-table-wrap {
  overflow-x: auto;
}
.de-pred-header {
  font-size: 0.68rem;
  font-weight: 700;
  letter-spacing: 0.04em;
  color: #334155;
  padding-bottom: 3px;
  padding-left: 2px;
}
.de-pred-header span { text-align: center; }
.de-pred-row {
  margin-bottom: 0.25rem;
}
.de-pred-label {
  font-size: 0.80rem;
  color: var(--muted);
  font-weight: 600;
  white-space: nowrap;
}
.de-bf-table th { font-size: 0.75rem; }
.de-joint-row td, .de-joint-row th {
  background: var(--teal-soft, #f0faf7) !important;
  font-weight: 700;
  color: var(--teal-strong, #0a4f49);
  border-top: 2px solid var(--teal-line, #cfe9e2) !important;
  border-bottom: 2px solid var(--teal-line, #cfe9e2) !important;
  padding: 6px 8px;
}
  "))
)

# ── Shared raincloud-plot helper (used by both modal and PDF download) ──────────
make_gg_violin <- function(vals, html_title, fill_col, line_col, log_thr,
                           exact_pct_above = NULL, exact_median_log10 = NULL) {
  df <- data.frame(y = vals, x = 0)

  dr   <- range(vals, na.rm = TRUE)
  pad  <- max(diff(dr) * 0.08, 0.15)
  y_lo <- dr[1] - pad
  y_hi <- dr[2] + pad

  all_int   <- seq(floor(y_lo), ceiling(y_hi))
  step      <- max(1L, ceiling(length(all_int) / 6L))
  base_brks <- all_int[seq(1, length(all_int), by = step)]

  bf_lbl <- function(x) {
    v <- 10^x
    ifelse(v >= 1e6 | v < 1e-3, paste0("10<sup>", sub("-", "&minus;", x), "</sup>"),
    ifelse(v >= 1000, paste0(round(v / 1000), "k"),
    ifelse(v >= 1,    as.character(round(v)),
                      as.character(signif(v, 1)))))
  }

  med_log   <- if (!is.null(exact_median_log10)) exact_median_log10
               else median(vals, na.rm = TRUE)
  med_bf    <- 10^med_log
  med_label <- if      (med_log >= 4)   paste0("&gt; 10<sup>", floor(med_log), "</sup>")
               else if (med_log <= -4)  paste0("&lt; 10<sup>", sub("-", "&minus;", ceiling(med_log)), "</sup>")
               else                     formatC(med_bf, format = "fg", digits = 3)

  k_label     <- if (is.finite(log_thr)) as.character(round(10^log_thr)) else NA_character_
  log_thr_neg <- -log_thr

  pct_above <- if (is.finite(log_thr))
                 paste0(if (!is.null(exact_pct_above)) round(exact_pct_above * 100, 1)
                        else round(mean(vals >= log_thr, na.rm = TRUE) * 100, 1),
                        "% above ", k_label)
               else NA_character_
  pct_below <- if (is.finite(log_thr_neg))
                 paste0(round(mean(vals <= log_thr_neg, na.rm = TRUE) * 100, 1),
                        "% below 1/", k_label)
               else NA_character_

  thr_neg_in_range <- is.finite(log_thr_neg) && log_thr_neg > y_lo && log_thr_neg < y_hi
  thr_in_range     <- is.finite(log_thr)     && log_thr     > y_lo && log_thr     < y_hi
  show_zero        <- 0 >= y_lo && 0 <= y_hi

  extra_brks <- c(
    if (show_zero)        0           else NULL,
    if (thr_in_range)     log_thr     else NULL,
    if (thr_neg_in_range) log_thr_neg else NULL
  )
  extra_lbls <- c(
    if (show_zero)        "1"                   else NULL,
    if (thr_in_range)     k_label               else NULL,
    if (thr_neg_in_range) paste0("1/", k_label) else NULL
  )
  too_close  <- function(b) any(abs(b - extra_brks) < 0.4)
  clean_base <- base_brks[!sapply(base_brks, too_close)]
  brks <- sort(c(clean_base, extra_brks))
  lbls <- ifelse(brks %in% extra_brks,
                 extra_lbls[match(brks, extra_brks)],
                 bf_lbl(brks))

  # Half violin (upper side only) with the box underneath it. Density as in ggplot2::geom_violin
  # (trim = FALSE, scale = "width"), drawn by hand because ggplot2 has no half-violin geom.
  vv   <- vals[is.finite(vals)]
  half <- ggplot2::geom_blank()
  if (length(unique(vv)) > 1L) {
    bw   <- stats::bw.nrd0(vv)
    dn   <- stats::density(vv, bw = bw, n = 512, from = min(vv) - 3 * bw, to = max(vv) + 3 * bw)
    poly <- data.frame(x = c(0.30 * dn$y / max(dn$y), rep(0, length(dn$y))), y = c(dn$x, rev(dn$x)))
    half <- ggplot2::geom_polygon(data = poly, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                                  fill = fill_col, color = line_col, alpha = 0.55)
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
    half +
    ggplot2::geom_boxplot(data = data.frame(x = -0.07, y = vv), ggplot2::aes(x = x, y = y, group = 1),
                          width = 0.09, fill = "white", color = line_col,
                          outlier.shape = NA, coef = 0, linewidth = 0.8) +
    ggplot2::annotate("richtext", y = med_log, x = -0.19, label = paste0("<b>", med_label, "</b>"), fill = NA, label.color = NA, label.padding = grid::unit(0, "pt"),
                      size = 2.9, color = line_col, fontface = "bold", hjust = 0.5) +
    ggplot2::coord_flip(xlim = c(-0.35, 0.35), ylim = c(y_lo, y_hi), clip = "off") +
    ggplot2::annotate("richtext", y = brks[brks >= y_lo - 0.04 * (y_hi - y_lo) & brks <= y_hi + 0.04 * (y_hi - y_lo)], x = -0.47,
                      label = lbls[brks >= y_lo - 0.04 * (y_hi - y_lo) & brks <= y_hi + 0.04 * (y_hi - y_lo)],
                      fill = NA, label.color = NA, label.padding = grid::unit(0, "pt"), size = 3.2, color = "#4d4d4d") +
    ggplot2::scale_y_continuous(name = "Bayes factor", breaks = brks, labels = lbls) +
    ggplot2::labs(x = NULL, title = html_title) +
    ggplot2::theme_minimal(base_size = 11.5) +
    ggplot2::theme(
      plot.title         = ggtext::element_markdown(hjust = 0.5, face = "bold", size = 12,
                                                    margin = ggplot2::margin(b = 4)),
      axis.text.y        = ggplot2::element_blank(),
      axis.ticks.y       = ggplot2::element_blank(),
      axis.text.x        = ggplot2::element_blank(),
      axis.title.x       = ggplot2::element_text(margin = ggplot2::margin(t = 30), size = 10, color = "#334155"),
      panel.grid.major.x = ggplot2::element_line(color = "#e2e8f0", linewidth = 0.4),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      plot.margin        = ggplot2::margin(8, 16, 8, 16)
    )

  if (show_zero)
    p <- p + ggplot2::geom_hline(yintercept = 0, color = "#334155",
                                 linewidth = 0.6, linetype = "solid")

  if (thr_in_range)
    p <- p + ggplot2::geom_hline(yintercept = log_thr, linetype = "dashed",
                                 color = "#0b5c55", linewidth = 1.0)

  if (thr_neg_in_range)
    p <- p + ggplot2::geom_hline(yintercept = log_thr_neg, linetype = "dashed",
                                 color = "#78350f", linewidth = 1.0)

  mid_y        <- (y_lo + y_hi) / 2
  thr_on_right <- (thr_in_range     && log_thr     > mid_y) ||
                  (thr_neg_in_range && log_thr_neg > mid_y)
  lbl_y        <- if (thr_on_right) y_lo else y_hi
  lbl_hjust    <- if (thr_on_right) 0    else 1

  if (!is.na(pct_above))
    p <- p + ggplot2::annotate("richtext", y = lbl_y, x = 0.32,
                               label = pct_above, hjust = lbl_hjust, fill = grDevices::adjustcolor("white", 0.9), label.color = NA, label.padding = grid::unit(2, "pt"), size = 3.1,
                               color = "#0b5c55", fontface = "italic")
  if (!is.na(pct_below))
    p <- p + ggplot2::annotate("richtext", y = lbl_y, x = 0.20,
                               label = pct_below, hjust = lbl_hjust, fill = grDevices::adjustcolor("white", 0.9), label.color = NA, label.padding = grid::unit(2, "pt"), size = 3.1,
                               color = "#78350f", fontface = "italic")
  p
}

# Pure computation — no reactive state, safe to run in a parallel worker.
# Defined at top level (not inside server()) so that forking (mclapply, on
# Unix/macOS) doesn't need to duplicate the entire live server() environment
# (reactive values, the Shiny session's open websocket, etc.) into every
# worker process, and so Windows' clusterExport can find it via a plain
# global-environment lookup.
compute_row_from_params <- function(p) {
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
      alternative_val <- if (identical(col$h1_relation, "≥")) "greater" else "less"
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

# ---------------------------------------------------------------------------
# Violated predictions: a theory that is only partly correct (two groups).
# k independent predictions H_0: theta_t - theta_c <= delta0 vs H_A: theta_t - theta_c > delta0; k - m of them are
# correct, m are violated (true difference <= delta0). Exact joint BF(jH_A vs UBM) and the 2 x 2 table
# (BF > tau) x (frequentist decision) without simulation.
# ---------------------------------------------------------------------------
dense_pmf <- function(v, wt, h) {
  keep <- wt >= 1e-12 * sum(wt); v <- v[keep]; wt <- wt[keep]
  idx <- round(v / h); off <- min(idx)
  pmf <- numeric(max(idx) - off + 1L)
  ag <- tapply(wt / sum(wt), idx - off + 1L, sum)
  pmf[as.integer(names(ag))] <- as.numeric(ag)
  list(off = off, pmf = pmf)
}

conv_classes <- function(classes, h) {
  d <- lapply(classes, function(cl) c(dense_pmf(cl$value, cl$w, h), list(count = cl$count)))
  L <- sum(vapply(d, function(x) x$count * (length(x$pmf) - 1L), numeric(1))) + 1
  nf <- nextn(L, c(2L, 3L, 5L)); prod_f <- 1
  for (x in d) prod_f <- prod_f * fft(c(x$pmf, numeric(nf - length(x$pmf))))^x$count
  r <- pmax(Re(fft(prod_f, inverse = TRUE)) / nf, 0)[seq_len(L)]
  list(off = sum(vapply(d, function(x) x$count * x$off, numeric(1))), pmf = r, h = h)
}

pmf_above <- function(d, log_thr) { s <- sum(d$pmf); if (s <= 0) return(0); sum(d$pmf[conv_values(d) > log_thr]) / s }

pmf_quantile <- function(d, p) { v <- conv_values(d); cs <- cumsum(d$pmf) / sum(d$pmf); v[which(cs >= p)[1]] }


# Exact per-prediction distribution for two groups: all count pairs on the truncated grid, log BF(H_A vs UBM)
# computed in log space (no underflow for strongly violated predictions) and the exact two-proportion z test.
violation_atoms_2grp <- function(n, p_ctrl, p_exp, h1_ref, delta, a_eff, w_tol = 1e-12, G = NULL) {
  kc_all <- 0:n; ke_all <- 0:n
  wc <- dbinom(kc_all, n, p_ctrl); we <- dbinom(ke_all, n, p_exp)
  kc <- kc_all[wc >= w_tol * max(wc)]; ke <- ke_all[we >= w_tol * max(we)]
  wc <- dbinom(kc, n, p_ctrl); we <- dbinom(ke, n, p_exp)
  G <- if (is.null(G)) max(2048L, 32L * ceiling(sqrt(n))) else G
  xs <- (seq_len(G) - 0.5) / G; dx <- 1 / G; xt <- xs + h1_ref
  logDc <- t(vapply(kc, function(k) dbeta(xs, k + 1, n - k + 1, log = TRUE), numeric(G)))
  logTe <- t(vapply(ke, function(k) suppressWarnings(
    pbeta(pmin(pmax(xt, 0), 1), k + 1, n - k + 1, lower.tail = FALSE, log.p = TRUE)), numeric(G)))
  rc <- apply(logDc, 1, max); re <- apply(logTe, 1, max)
  rc[!is.finite(rc)] <- 0; re[!is.finite(re)] <- 0
  M <- (exp(logDc - rc) %*% t(exp(logTe - re))) * dx
  den <- sum(1 - punif(xt)) * dx
  log_ha <- log(M) + outer(rc, re, "+") - log(den)
  KC <- matrix(kc, length(kc), length(ke)); KE <- matrix(ke, length(kc), length(ke), byrow = TRUE)
  ph_c <- KC / n; ph_e <- KE / n
  se <- sqrt(ph_c * (1 - ph_c) / n + ph_e * (1 - ph_e) / n)
  z <- ifelse(se > 0, (ph_e - ph_c - delta) / se, 0)
  rej <- pnorm(z, lower.tail = FALSE) <= a_eff
  list(value = as.vector(log_ha), w = as.vector(outer(wc, we)), sig = as.vector(rej))
}

# One scenario: k predictions, m violated (true theta_t = theta_c + diff_v), the others correct (true theta_t = theta_a).
# Per-prediction outcomes depend only on n and the true parameters, not on m: computed once per grid and reused.
violation_cached <- function(cache, key, fn) {
  if (is.null(cache)) return(fn())
  if (is.null(cache[[key]])) assign(key, fn(), envir = cache)
  get(key, envir = cache)
}

violation_scenario <- function(n, k, m, theta_c, theta_a, diff_v, delta0 = 0, eps = 1e-10, alpha = 0.05,
                               bonferroni = FALSE, rule = "all", tau = 10, h = 0.01, w_tol = 1e-12, G = NULL, cache = NULL) {
  a_eff <- if (bonferroni) alpha / k else alpha
  h1 <- shift_ref_by_wiggle(delta0, "≥", eps)
  cls <- list(); counts <- c(k - m, m); p_exp <- c(theta_a, theta_c + diff_v)
  for (j in 1:2) if (counts[j] > 0) {
    at <- violation_cached(cache, sprintf("%d|%.15g|%.15g|%.15g|%.15g|%.15g|%g|%s", n, theta_c, p_exp[j], h1, delta0, a_eff, w_tol, format(G)),
                           function() violation_atoms_2grp(n, theta_c, p_exp[j], h1, delta0, a_eff, w_tol, G))
    ok <- is.finite(at$value)
    cls[[length(cls) + 1]] <- list(value = at$value[ok], w = at$w[ok], sig = at$sig[ok], count = counts[j])
  }
  full <- conv_classes(cls, h)
  log_thr <- log(tau)
  p_bf <- pmf_above(full, log_thr)
  restr <- function(use_sig) {
    cl2 <- lapply(cls, function(cl) { keep <- if (use_sig) cl$sig else !cl$sig; list(value = cl$value, w = cl$w * keep, count = cl$count) })
    mass <- prod(vapply(cl2, function(cl) sum(cl$w)^cl$count, numeric(1)))
    if (mass <= 0) return(list(mass = 0, p_bf = 0))
    cl2 <- lapply(cl2, function(cl) { k2 <- cl$w > 0; list(value = cl$value[k2], w = cl$w[k2], count = cl$count) })
    list(mass = mass, p_bf = mass * pmf_above(conv_classes(cl2, h), log_thr))
  }
  if (identical(rule, "all")) { r <- restr(TRUE); p_e <- r$mass; both <- r$p_bf }
  else { r <- restr(FALSE); p_e <- 1 - r$mass; both <- p_bf - r$p_bf }
  tab <- c(both = both, bf_only = p_bf - both, freq_only = p_e - both, neither = 1 - p_bf - p_e + both)
  tab <- pmax(tab, 0)
  list(n = n, k = k, m = m, full = full, p_bf = p_bf, p_freq = p_e, cells = tab,
       agree = sum(tab[c("both", "neither")]), disagree = sum(tab[c("bf_only", "freq_only")]),
       median_log10 = pmf_quantile(full, 0.5) / log(10), q25 = pmf_quantile(full, 0.25) / log(10),
       q75 = pmf_quantile(full, 0.75) / log(10))
}

violation_density <- function(d, n = 120) {
  v <- conv_values(d) / log(10); p <- d$pmf / sum(d$pmf)
  keep <- p > 1e-14; v <- v[keep]; p <- p[keep] / sum(p[keep])
  mu <- sum(p * v); s <- sqrt(sum(p * (v - mu)^2))
  q <- function(pr) v[which(cumsum(p) >= pr)[1]]
  iqr <- q(0.75) - q(0.25)
  bw <- max(0.4 * min(s, if (iqr > 0) iqr / 1.34 else s), 5 * d$h / log(10), 1e-6)
  rng <- c(q(0.0005) - 3 * bw, q(0.9995) + 3 * bw)
  dn <- stats::density(v, weights = p, bw = bw, n = n, from = rng[1], to = rng[2])
  data.frame(x = dn$x, d = dn$y / max(dn$y))
}

# All scenarios of the grid m x (true difference of the violated) x N. Returns list(rows, dens).
run_violation_grid <- function(ms, diffs_v, ns, ks, theta_c, theta_a, delta0, eps, alpha, bonferroni, rule, tau,
                               h = 0.01, w_tol = 1e-12, G = NULL, progress = NULL) {
  grid <- do.call(rbind, lapply(ks, function(k) do.call(rbind, lapply(ms[ms <= k], function(m) {
    dv <- if (m == 0) NA_real_ else diffs_v
    expand.grid(k = k, m = m, theta_v = dv, n = ns, KEEP.OUT.ATTRS = FALSE)
  }))))
  rows <- vector("list", nrow(grid)); dens <- vector("list", nrow(grid))
  cache <- new.env(parent = emptyenv())       # outcomes per (n, true parameter) are shared by all scenarios
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    sc <- violation_scenario(n = g$n, k = g$k, m = g$m, theta_c = theta_c, theta_a = theta_a,
                             diff_v = if (is.na(g$theta_v)) 0 else g$theta_v, delta0 = delta0, eps = eps,
                             alpha = alpha, bonferroni = bonferroni, rule = rule, tau = tau, h = h, w_tol = w_tol, G = G,
                             cache = cache)
    rows[[i]] <- data.frame(id = i, k = g$k, m = g$m, theta_v = g$theta_v, n = g$n,
                            median_log10 = sc$median_log10, q25 = sc$q25, q75 = sc$q75,
                            p_bf = sc$p_bf, p_test = sc$p_freq, agree = sc$agree, disagree = sc$disagree,
                            bf_only = unname(sc$cells["bf_only"]), test_only = unname(sc$cells["freq_only"]))
    dens[[i]] <- violation_density(sc$full)
    if (!is.null(progress)) progress(i, nrow(grid))
  }
  list(rows = do.call(rbind, rows), dens = dens)
}

# x-axis marks (log10 BF values) for the compressed axis: keep the marks apart and always include 0
violation_x_breaks <- function(raw_range, tx) {
  cand <- sort(unique(c(0, outer(c(-1, 1), c(1, 2, 5) %o% 10^(0:4)))))
  cand <- cand[cand >= raw_range[1] & cand <= raw_range[2]]
  pos <- tx(cand); gap <- 0.075 * diff(tx(raw_range))
  keep <- cand == 0
  for (i in order(abs(cand))) if (!keep[i] && all(abs(pos[i] - pos[keep]) >= gap)) keep[i] <- TRUE
  round(cand[keep])
}

violation_axis_labels <- function(v) parse(text = ifelse(v == 0, "1", paste0("10^{", as.integer(v), "}")))

violation_axis_breaks <- function(lims) {
  b <- pretty(lims, n = 6)
  b <- b[abs(b - round(b)) < 1e-9 & b >= lims[1L] & b <= lims[2L]]
  round(b)
}

# Plot of violated-predictions scenarios. "blocks": one block per number of violated predictions m (colour = N).
# "one": all m in a single plot (colour = m, N as rows). Left: half violins of BF(jH_A vs UBM) with box (median, quartiles);
# right: agreement / disagreement of the Bayes factor and the frequentist test.
violation_plot_core <- function(rows, dens, show, tau, x_scale, layout, y_lab) {
  ns <- sort(unique(rows$n)); ms_all <- sort(unique(rows$m))
  one <- identical(layout, "one") && length(ms_all) > 1L
  m_cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
  pal <- if (one) stats::setNames(rep_len(m_cols, length(ms_all)), as.character(ms_all)) else
    stats::setNames(grDevices::colorRampPalette(c("#a9c4f5", "#1e3a8a"))(length(ns)), as.character(ns))
  # "compressed": signed power of log10 BF, so that large |log10 BF| take little room and the region around BF = 1 stays readable
  tx <- function(v) sign(v) * abs(v)^0.4
  xinfo <- function(dl) {         # range and marks of the horizontal axis for a list of densities
    r_raw <- range(unlist(lapply(dl, function(d) range(d$x))), 0, log10(tau)); r <- tx(r_raw)
    list(xr = r + c(-0.04, 0.04) * diff(r), xb = violation_x_breaks(r_raw, tx))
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
      ggplot2::scale_x_continuous(breaks = tx(xi$xb), labels = violation_axis_labels(xi$xb), limits = xi$xr, expand = c(0, 0)) +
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

make_violation_plot <- function(res, show = "agree", tau = 10, x_scale = "same", layout = "blocks") {
  violation_plot_core(res$rows, res$dens, show, tau, x_scale, layout, expression(paste("True difference ", (theta[t] - theta[c]), " of the violated predictions")))
}

# ---------------------------------------------------------------------------
# Figure of the manuscript (violated_predictions_plot.R): base-R version used for the PDF download
# and, in part, as the model for the interactive plot (compressed axis, shading beyond tau, boxes on the baselines).
# ---------------------------------------------------------------------------
pp_col_N <- c("#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b")
pp_choose_break <- function(lims, x_compress) {      # lims: matrix, one row (min, max of log10 BF) per distribution
  lims <- lims[order(lims[, 1]), , drop = FALSE]; full <- range(lims)
  best <- list(brk = -Inf, share = 20 / diff(full)); hi <- lims[1, 2]
  for (i in seq_len(nrow(lims))[-1]) {
    if (lims[i, 1] > hi) {
      brk <- floor((lims[i, 1] - min(5, (lims[i, 1] - hi) / 2)) / 5) * 5; brk <- max(brk, hi)
      width <- (full[2] - brk) + (brk - full[1]) * x_compress
      if (20 / width > best$share) best <- list(brk = brk, share = 20 / width)
    }
    hi <- max(hi, lims[i, 2])
  }
  best$brk
}
pp_to_plot <- function(L, ax) ifelse(L >= ax$brk, L, ax$brk + (L - ax$brk) * ax$compress)
pp_from_plot <- function(x, ax) ifelse(x >= ax$brk, x, ax$brk + (x - ax$brk) / ax$compress)
pp_nice_step <- function(lim) { steps <- c(1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000); steps[which(diff(lim) / steps <= 7)[1]] }
pp_ticks <- function(xlim, ax) {
  Lr <- pp_from_plot(xlim, ax); brk <- ax$brk
  if (!is.finite(brk)) { st <- pp_nice_step(Lr); return(seq(ceiling(Lr[1] / st) * st, floor(Lr[2] / st) * st, by = st)) }
  st_right <- pp_nice_step(c(brk, Lr[2]))
  right <- seq(ceiling((brk + 0.4 * st_right) / st_right) * st_right, 0, by = st_right)
  st_left <- pp_nice_step(c(Lr[1], brk))
  cand <- seq(ceiling(Lr[1] / st_left) * st_left, brk - st_left, by = st_left); left <- numeric(0)
  for (L in cand) {
    far_prev <- length(left) == 0 || (L - left[length(left)]) * ax$compress >= 0.9 * st_right
    far_break <- (brk - L) * ax$compress >= 0.4 * st_right
    if (far_prev && far_break) left <- c(left, L)
  }
  c(left, right)
}
pp_axis <- function(xlim, ax, log10_thr) {
  L <- pp_ticks(xlim, ax)
  abline(v = pp_to_plot(L, ax), col = "#EEF2F6", lwd = 1)
  labels <- ifelse(L == 0, "1", ifelse(L == 1, "10", paste0("10^", L)))
  axis(1, at = pp_to_plot(L, ax), labels = parse(text = labels))
  abline(v = pp_to_plot(log10_thr, ax), lty = 2)
  if (is.finite(ax$brk)) {
    abline(v = ax$brk, col = "grey70", lwd = 1)
    usr <- par("usr"); dx <- 0.012 * diff(usr[1:2]); dy <- 0.012 * diff(usr[3:4])
    for (o in c(-0.6, 0.6) * dx) segments(ax$brk + o - dx / 2, usr[3] - dy, ax$brk + o + dx / 2, usr[3] + dy, xpd = NA, lwd = 1.2)
  }
}
# One figure for one (k, m): rows d (n, theta_v, q25, median_log10, q75, bf_only), densities dl (x = log10 BF, d = density)
pp_draw <- function(d, dl, k, m, tau, strength_lab = expression(theta[0])) {
  col_line <- "#475569"; rh <- 0.9; x_compress <- 0.12; font_scale <- 1.3; log10_thr <- log10(tau)
  N_vals <- sort(unique(d$n)); n_N <- length(N_vals)
  vkey <- ifelse(is.na(d$theta_v), "none", as.character(d$theta_v))
  tv <- sort(unique(d$theta_v)); has_none <- any(is.na(d$theta_v))
  vals <- if (has_none && !length(tv)) NA_real_ else tv
  step <- n_N + rh
  centre <- (seq_along(vals) - 1) * step                                    # equal gaps: gaps in proportion to the value left large empty areas and overlapping N labels
  names(centre) <- if (has_none && !length(tv)) "none" else as.character(tv)
  i_row <- match(d$n, N_vals); y_row <- unname(centre[vkey]) - (n_N - 1) / 2 + (i_row - 1)
  y_lim <- c(min(y_row) - 0.6, max(y_row) + rh + 0.2)
  cols <- grDevices::colorRampPalette(pp_col_N)(max(n_N, 2))[i_row]
  lims <- t(sapply(dl, function(x) range(x$x))); ax <- list(brk = pp_choose_break(lims, x_compress), compress = x_compress)
  size_scale <- min(1, par("din") / c(10, 7.5))
  op <- par(c("mar", "mgp", "cex.axis", "cex")); on.exit({ graphics::layout(1); par(op) })
  graphics::layout(matrix(1:2, nrow = 1), widths = c(5, 1.4))
  par(mar = c(4.2, 4.4, 1.6, 0.6), mgp = c(2.6, 0.7, 0), cex.axis = 0.85); par(cex = par("cex") * font_scale * size_scale)
  xlim <- pp_to_plot(range(unlist(lapply(seq_len(nrow(d)), function(i) c(dl[[i]]$x, d$q25[i], d$q75[i])))), ax)
  plot(NA, xlim = xlim, ylim = y_lim, xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i",
       xlab = bquote(paste("BF(", italic(jH)[italic(A)], " vs. ", italic(UBM), "), ", .(k), " joint predictions")), ylab = "")
  pp_axis(xlim, ax, log10_thr)
  mtext(sprintf("%d of %d predictions violated", m, k), side = 3, line = 0.2, adj = 0, cex = par("cex") * 0.7)
  for (j in order(y_row, decreasing = TRUE)) {
    x <- pp_to_plot(dl[[j]]$x, ax); h <- dl[[j]]$d / max(dl[[j]]$d) * rh; y <- y_row[j]; col <- cols[j]
    segments(min(x), y, max(x), y, col = col, lwd = 1)
    polygon(c(x, rev(x)), c(y + h, rep(y, length(x))), col = adjustcolor(col, alpha.f = 0.35), border = NA)
    above <- x >= pp_to_plot(log10_thr, ax)
    if (sum(above) >= 2) { xa <- x[above]; polygon(c(xa, rev(xa)), c(y + h[above], rep(y, length(xa))), col = adjustcolor(col, alpha.f = 0.9), border = NA) }
    lines(x, y + h, col = col, lwd = 1)
  }
  for (j in seq_len(nrow(d))) {
    b <- pp_to_plot(c(d$q25[j], d$median_log10[j], d$q75[j]), ax); hh <- 0.13 * rh
    rect(b[1], y_row[j] - hh, b[3], y_row[j] + hh, col = "white", border = col_line, lwd = 1.2)
    segments(b[2], y_row[j] - hh, b[2], y_row[j] + hh, col = col_line, lwd = 2.5)
  }
  axis(2, at = y_row, labels = d$n, las = 1, cex.axis = 0.7, tcl = -0.3, gap.axis = -1)
  mtext("Sample size per prediction (N)", side = 2, line = 2.9, cex = par("cex")); box()
  par(mar = c(4.2, 0.6, 1.6, 4.5))
  plot(NA, xlim = c(-0.12, 1.12), ylim = y_lim, xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i", xlab = "", ylab = "")
  mtext("P(disagreement)", side = 1, line = par("mgp")[1], cex = par("cex"), xpd = NA)
  abline(v = c(0, 0.5, 1), col = "#EEF2F6"); axis(1, at = c(0, 0.5, 1), labels = c("0", ".5", "1"), gap.axis = -1)
  for (key in unique(vkey)) { kk <- which(vkey == key); kk <- kk[order(y_row[kk])]; lines(d$bf_only[kk], y_row[kk], col = col_line, lwd = 1) }
  points(d$bf_only, y_row, pch = 19, col = cols, cex = 1.1); box()
  axis(4, at = centre, labels = if (has_none && !length(tv)) "none" else formatC(tv, format = "f", digits = 2), las = 1)
  mtext(strength_lab, side = 4, line = 3.2, las = 0, cex = par("cex"))
  invisible(ax$brk)
}
# The whole grid as a multi-page PDF: one page per (k, m)
pp_pdf <- function(res, tau, file, strength_lab = expression(theta[0])) {
  grDevices::pdf(file, width = 10, height = 7.5, onefile = TRUE); on.exit(grDevices::dev.off())
  for (kk in sort(unique(res$rows$k))) for (mm in sort(unique(res$rows$m[res$rows$k == kk]))) {
    d <- res$rows[res$rows$k == kk & res$rows$m == mm, , drop = FALSE]
    pp_draw(d, res$dens[d$id], kk, mm, tau, strength_lab)
  }
}

# Interactive (Plotly) version of the same figure: hover shows the numbers behind every violin.
make_violation_plotly <- function(res, tau = 10, x_scale = "same", layout = "blocks", strength_lab = "True θ of violated") {
  rows <- res$rows; dens <- res$dens
  AX <- list(brk = -Inf, compress = 0.12)
  tx <- function(v) pp_to_plot(v, AX)
  xinfo <- function(dl) {
    lims <- t(sapply(dl, function(d) range(d$x)))
    AX <<- list(brk = pp_choose_break(lims, 0.12), compress = 0.12)
    r <- tx(range(lims, 0, log10(tau)))
    xr <- r + c(-0.02, 0.02) * diff(r)
    list(xr = xr, xb = pp_ticks(xr, AX), ax = AX)
  }
  if (identical(layout, "one") && length(unique(rows$m)) > 1L) {
    # all m in one figure span hundreds of orders of magnitude: the same compressed axis as in the saved PDF
    tx <- function(v) sign(v) * abs(v)^0.4
    xinfo <- function(dl) { r_raw <- range(unlist(lapply(dl, function(d) range(d$x))), 0, log10(tau)); r <- tx(r_raw)
      list(xr = r + c(-0.04, 0.04) * diff(r), xb = violation_x_breaks(r_raw, tx), ax = list(brk = -Inf)) }
  }
  xall <- xinfo(dens)
  ms_all <- sort(unique(rows$m)); ns <- sort(unique(rows$n))
  one <- identical(layout, "one") && length(ms_all) > 1L
  m_cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
  pal <- if (one) stats::setNames(rep_len(m_cols, length(ms_all)), as.character(ms_all)) else
    stats::setNames(grDevices::colorRampPalette(pp_col_N)(max(length(ns), 2))[seq_along(ns)], as.character(ns))
  blocks <- list()
  for (kk in sort(unique(rows$k))) {
    mk <- sort(unique(rows$m[rows$k == kk]))
    if (one && length(mk) > 1L) blocks[[length(blocks) + 1L]] <- list(k = kk, ms = mk)
    else for (mm in mk) blocks[[length(blocks) + 1L]] <- list(k = kk, ms = mm)
  }
  panels <- list(); heights <- numeric(0); titles <- list()
  for (blk in blocks) {
    mb <- blk$ms; k <- blk$k; multi <- length(mb) > 1L
    d <- rows[rows$k == k & rows$m %in% mb, , drop = FALSE]
    xi <- if (identical(x_scale, "separate")) xinfo(dens[d$id]) else xall
    AX <- xi$ax
    groups <- sort(unique(d$theta_v), decreasing = TRUE, na.last = TRUE)
    d$y <- NA_real_; y0 <- 0; centers <- numeric(0); glab <- character(0)
    for (g in rev(groups)) {
      idx <- if (is.na(g)) which(is.na(d$theta_v)) else which(d$theta_v == g)
      nn <- sort(unique(d$n[idx])); mg <- sort(unique(d$m[idx]))
      d$y[idx] <- y0 + (match(d$n[idx], nn) - 1) * length(mg) + (length(mg) - match(d$m[idx], mg))
      centers <- c(centers, mean(unique(d$y[idx]))); glab <- c(glab, if (is.na(g)) "none" else formatC(g, format = "f", digits = 2))
      y0 <- y0 + length(nn) * length(mg) + 1.1
    }
    left <- plot_ly()
    right <- plot_ly()
    bx <- list(); md <- numeric(0); my <- numeric(0); dots <- NULL
    for (i in seq_len(nrow(d))) {
      dd <- dens[[d$id[i]]]; key <- if (one) as.character(d$m[i]) else as.character(d$n[i]); col <- pal[[key]]
      tip <- sprintf("N = %d, m = %d of k = %d<br>%s: %s<br>median log10 BF = %.2f (IQR %.2f to %.2f)<br>P(BF > %g) = %.3f<br>P(test significant) = %.3f<br>P(disagreement) = %.3f",
                     d$n[i], d$m[i], d$k[i], strength_lab, if (is.na(d$theta_v[i])) "none" else formatC(d$theta_v[i], format = "f", digits = 2),
                     d$median_log10[i], d$q25[i], d$q75[i], tau, d$p_bf[i], d$p_test[i], d$bf_only[i])
      off <- 0; hf <- 0.9
      left <- add_trace(left, x = tx(c(dd$x, rev(dd$x))), y = d$y[i] + off + c(hf * dd$d, rep(0, nrow(dd))), type = "scatter", mode = "lines",
                        fill = "toself", fillcolor = adjustcolor(col, if (one) 0.38 else 0.35), line = list(color = col, width = 1), hoveron = "fills+points",
                        text = tip, hoverinfo = "text", showlegend = FALSE)
      ab <- dd$x >= log10(tau)                                              # darker part beyond tau: its area is P(BF > tau)
      if (sum(ab) >= 2) left <- add_trace(left, x = tx(c(dd$x[ab], rev(dd$x[ab]))), y = d$y[i] + c(hf * dd$d[ab], rep(0, sum(ab))), type = "scatter", mode = "lines",
                        fill = "toself", fillcolor = adjustcolor(col, 0.9), line = list(width = 0), hoverinfo = "none", showlegend = FALSE)
      yt <- d$y[i] + 0.12; yb <- d$y[i] - 0.12                                 # box lies inside its own density, on the baseline
      bx[[i]] <- list(col = col, x = tx(c(d$q25[i], d$q75[i], d$q75[i], d$q25[i], d$q25[i], NA)), y = c(yt, yt, yb, yb, yt, NA))
      md <- c(md, tx(d$median_log10[i]), tx(d$median_log10[i]), NA); my <- c(my, yt, yb, NA)
      yd <- d$y[i]
      dots <- rbind(dots, data.frame(x = d$bf_only[i], y = yd, col = col, tip = tip, grp = paste(d$theta_v[i], d$m[i]), stringsAsFactors = FALSE))
    }
    for (cc in unique(vapply(bx, function(b) b$col, ""))) {                      # boxes: one trace per colour, medians: one trace
      sel <- Filter(function(b) b$col == cc, bx)
      left <- add_trace(left, x = unlist(lapply(sel, `[[`, "x")), y = unlist(lapply(sel, `[[`, "y")), type = "scatter", mode = "lines", fill = "toself", fillcolor = "rgba(255,255,255,1)",
                        line = list(color = "#475569", width = 1.2), hoverinfo = "none", showlegend = FALSE)
    }
    left <- add_trace(left, x = md, y = my, type = "scatter", mode = "lines", line = list(color = "#475569", width = 2.5), hoverinfo = "none", showlegend = FALSE)
    lc <- if (multi) dots$col else rep("#475569", nrow(dots))                  # connect the points that belong together (same strength and m, across N)
    for (cc in unique(lc)) {
      lx <- numeric(0); ly <- numeric(0)
      for (gg in unique(dots$grp[lc == cc])) {
        dg <- dots[dots$grp == gg & lc == cc, , drop = FALSE]; dg <- dg[order(dg$y), , drop = FALSE]
        if (nrow(dg) > 1L) { lx <- c(lx, dg$x, NA); ly <- c(ly, dg$y, NA) }
      }
      if (length(lx)) right <- add_trace(right, x = lx, y = ly, type = "scatter", mode = "lines", line = list(color = cc, width = 1),
                                         opacity = 0.7, hoverinfo = "none", showlegend = FALSE)
    }
    right <- add_trace(right, x = dots$x, y = dots$y, type = "scatter", mode = "markers", marker = list(color = dots$col, size = if (multi) 6 else 8),
                       text = dots$tip, hoverinfo = "text", showlegend = FALSE)
    ttl <- if (multi) paste0(sprintf("<b>All numbers of violated predictions (k = %d)</b>  ", k), paste(sprintf("<span style='color:%s'>\u25cf</span> m = %d", pal[as.character(mb)], mb), collapse = "  ")) else sprintf("<b>%d of %d predictions violated</b>", mb, k)
    ylim <- c(-0.7, max(d$y) + 1.1)
    nsep <- list()                                                      # light lines between the sample sizes of one group, so rows are clearly tied to their N
    for (g in unique(d$theta_v)) {
      dgp <- d[if (is.na(g)) is.na(d$theta_v) else which(d$theta_v == g), , drop = FALSE]; nn <- sort(unique(dgp$n))
      for (q in seq_len(length(nn) - 1L)) {
        yb <- (min(dgp$y[dgp$n == nn[q]]) + max(dgp$y[dgp$n == nn[q + 1L]])) / 2
        nsep[[length(nsep) + 1L]] <- list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = yb, y1 = yb, layer = "below", line = list(dash = "dot", color = "#cbd5e1", width = 1))
      }
    }
    left <- layout(left,
      xaxis = list(range = xi$xr, tickvals = tx(xi$xb), ticktext = ifelse(xi$xb == 0, "1", ifelse(xi$xb == 1, "10", paste0("10<sup>", xi$xb, "</sup>"))), zeroline = FALSE,
                   title = sprintf("BF(jH<sub>A</sub> vs UBM), %d joint predictions", k), showline = TRUE, mirror = TRUE),
      yaxis = list(range = ylim, tickvals = as.numeric(tapply(d$y, paste(d$theta_v, d$n), mean)), ticktext = paste0(d$n[match(names(tapply(d$y, paste(d$theta_v, d$n), mean)), paste(d$theta_v, d$n))]), title = "Sample size per prediction (N)", showgrid = FALSE, zeroline = FALSE, showline = TRUE, mirror = TRUE),
      shapes = c(if (is.finite(xi$ax$brk)) list(list(type = "line", x0 = xi$ax$brk, x1 = xi$ax$brk, y0 = ylim[1], y1 = ylim[2], line = list(color = "#b8c0cc", width = 1))), list(list(type = "line", x0 = tx(log10(tau)), x1 = tx(log10(tau)), y0 = ylim[1], y1 = ylim[2], line = list(dash = "dash", color = "#475569", width = 1))), list()),
      legend = list(orientation = "h", y = -0.25))
    right <- layout(right, xaxis = list(zeroline = FALSE, range = c(-0.12, 1.12), tickvals = c(0, .5, 1), ticktext = c("0", ".5", "1"), title = "P(disagreement)", showline = TRUE, mirror = TRUE),
      yaxis = list(range = ylim, tickvals = centers, ticktext = glab, side = "right", showgrid = FALSE, zeroline = FALSE, showline = TRUE, mirror = TRUE, title = strength_lab))
    titles[[length(titles) + 1L]] <- ttl
    panels[[length(panels) + 1L]] <- subplot(left, right, widths = c(0.8, 0.2), titleX = TRUE, titleY = TRUE, margin = 0.04)
    heights <- c(heights, max(d$y) + 3.2 + (if (multi) 1.2 else 0))
  }
  hh <- heights / sum(heights); tops <- 1 - c(0, cumsum(hh))[seq_along(hh)]       # panels are stacked from the top in the given order
  px <- round(sum(heights) * (if (one) 14 else max(20, min(30, 750 / sum(heights)))) + 90)
  p <- subplot(panels, nrows = length(panels), heights = hh, margin = min(0.06, 40 / px), titleX = TRUE, titleY = TRUE)   # 40 px on each side of a block
  gap <- min(0.06, 40 / px)
  ann <- lapply(seq_along(titles), function(i) list(text = titles[[i]], x = 0, y = tops[i] - (if (i > 1L) gap else 0) + 4 / px, xref = "paper", yref = "paper",
                                                     xanchor = "left", yanchor = "bottom", showarrow = FALSE, font = list(size = 13)))
  p <- layout(p, annotations = ann)
  config(layout(p, height = px, margin = list(l = 60, r = 60, t = 55, b = 40), hovermode = "closest",
                font = list(size = 11), showlegend = FALSE), displaylogo = FALSE)
}

# Functions that must be exported to PSOCK workers on Windows.
.worker_fns <- c(
  "combine_powers",
  "compute_row_from_params", "single_pred_2grp_atoms", "bf_conv_cumulative",
  "fft_convolve", "conv_prop_above", "conv_weighted_median", "conv_sample",
  "conv_values", "atom_mean", "safe_num", "clamp01", "clamp11",
  "bf_two_group_matrix", "bf_two_group_single", "ha_prior_vol_two_group",
  "two_group_power_exact"
)

server <- function(input, output, session) {
  stored <- reactiveValues()
  row_sim_results <- reactiveValues()
  active_side_store <- reactiveValues()
  handlers_created <- reactiveValues()
  show_hist_handlers_created  <- reactiveValues()
  show_atoms_handlers_created <- reactiveValues()
  # Stores data for the most-recently opened BF boxplot (used by the PDF download)
  hist_data <- reactiveValues(
    log_h0 = NULL, log_ha = NULL, log_ratio = NULL,
    log_thr = NULL, bf_prefix = NULL, modal_title = NULL
  )
  cell_sync_created <- reactiveValues()
  n_sync_created    <- reactiveValues()
  n_side_registered <- new.env(parent = emptyenv())
  sync_lock <- reactiveVal(FALSE)
  selected_plot_row <- reactiveVal(1)
  results_valid <- reactiveVal(FALSE)
  has_results <- reactiveVal(FALSE)
  observe(shinyjs::toggleClass("dock_after", "on", condition = isTRUE(has_results())))
  observe({
    ids <- c("show_all_plots", "show_heatmap", "download_results", "download_results_docx")
    if (has_results()) lapply(ids, shinyjs::enable) else lapply(ids, shinyjs::disable)
  })
  results_display_version <- reactiveVal(0L)
  restore_n_trigger       <- reactiveVal(0L)
  compute_pending <- reactiveVal(FALSE)
  compute_queue   <- reactiveVal(NULL)
  compute_row_rv  <- reactiveVal(0L)
  heatmap_data  <- reactiveValues(z_ha=NULL, z_h0=NULL, z_freq=NULL,
                                   n_vals=NULL, n_cols_val=NULL, thr=NULL)
  heatmap_rv    <- reactiveVal(NULL)
  all_plots_rv  <- reactiveVal(NULL)
  nf_result_rv     <- reactiveVal(NULL)
  nf_results_valid <- reactiveVal(TRUE)
  nf_bf_data_rv <- reactiveVal(NULL)
  nf_mem <- reactiveValues()   # persists nf_target / nf_max_n / nf_bf_type across tab switches
  output$heatmap_plot          <- renderPlotly({ req(heatmap_rv());   heatmap_rv()   })
  output$all_power_curves_plot <- renderPlotly({ req(all_plots_rv()); all_plots_rv() })
  output$nf_result             <- renderUI({     nf_result_rv()                      })

  output$hypotheses_tab_ui <- renderUI({
    unblock_trigger()
    if (isolate(render_blocked())) return(NULL)
    n_pred <- max(1L, safe_num(as.integer(confirmed_n_cols()), 1L))
    wiggle <- safe_num(input$h1_wiggle, 0.0000000001)
    init_column_defaults()

    th <- function(lbl, ...) tags$th(style = "padding:4px 10px 8px; font-size:11px; color:#374151; font-weight:700; text-align:left; white-space:nowrap;", lbl, ...)
    sep_style <- "border-left:2px solid #e5e7eb; padding-left:14px;"
    pred_vols <- lapply(seq_len(n_pred), function(i) {
      rel_v  <- stored[[paste0("col_", i, "_h1_relation")]] %||% "≥"
      ref_v  <- stored[[paste0("col_", i, "_h1_ref")]]      %||% 0
      h0_rel <- if (identical(rel_v, "≥")) "≤" else "≥"
      list(
        rel_v  = rel_v, ref_v = ref_v, h0_rel = h0_rel,
        vol_ha = ha_prior_vol_two_group(shift_ref_by_wiggle(ref_v, rel_v, wiggle), rel_v),
        vol_h0 = ha_prior_vol_two_group(ref_v, h0_rel)
      )
    })

    rows <- lapply(seq_len(n_pred), function(i) {
      pc_v  <- stored[[paste0("col_", i, "_p_ctrl")]] %||% 0.5
      pe_v  <- stored[[paste0("col_", i, "_p_exp")]]  %||% 0.6
      pv    <- pred_vols[[i]]
      ha_ref_disp <- nf_fmt_ref(shift_ref_by_wiggle(pv$ref_v, pv$rel_v, wiggle), pv$ref_v)
      h0_ref_disp <- nf_fmt_ref(pv$ref_v, pv$ref_v)
      ha_full <- paste0("H<sub>A</sub>: θ_t − θ_c ", pv$rel_v, " ", ha_ref_disp)
      h0_full <- paste0("H₀: θ_t − θ_c ", pv$h0_rel, " ", h0_ref_disp)
      max_bf_ha  <- if (isTRUE(pv$vol_ha > 0)) fmt(1 / pv$vol_ha, digits = 2) else "∞"
      max_bf_h0  <- if (isTRUE(pv$vol_h0 > 0)) fmt(1 / pv$vol_h0, digits = 2) else "∞"
      max_bf_rat <- "∞"  # BF(Ha vs H0) is unbounded (grows with N when true effect is in Ha)
      tags$tr(
        tags$td(style = "padding:3px 10px 3px 0; font-size:13px; color:#374151; font-weight:600; white-space:nowrap;",
                paste("Prediction", i)),
        tags$td(style = "padding:3px 5px;",
          div(style = "font-size:12px; color:#0b5c55; font-family:monospace; white-space:nowrap; margin-bottom:4px;", HTML(ha_full)),
          div(style = "display:flex; gap:4px; align-items:center;",
            sr_label(paste0("hyp_h1_rel_", i), paste0("H_A relation for prediction ", i)),
            selectInput(paste0("hyp_h1_rel_", i), NULL, choices = c("≤", "≥"), selected = pv$rel_v, width = "65px"),
            sr_label(paste0("hyp_h1_ref_", i), paste0("H_A reference value for prediction ", i)),
            numericInput(paste0("hyp_h1_ref_", i), NULL, value = pv$ref_v, min = -1, max = 1, step = 0.000001, width = "100px")
          )
        ),
        tags$td(style = "padding:3px 10px; font-size:12px; color:#334155; font-family:monospace; white-space:nowrap;", h0_full),
        tags$td(style = paste0("padding:3px 5px; ", sep_style),
                sr_label(paste0("hyp_p_exp_", i), paste0("Assumed treatment probability for prediction ", i)),
                numericInput(paste0("hyp_p_exp_",  i), NULL, value = pe_v, min = 0, max = 1, step = 0.01, width = "80px")),
        tags$td(style = "padding:3px 5px;",
                sr_label(paste0("hyp_p_ctrl_", i), paste0("Assumed control probability for prediction ", i)),
                numericInput(paste0("hyp_p_ctrl_", i), NULL, value = pc_v, min = 0, max = 1, step = 0.01, width = "80px")),
        tags$td(style = paste0("padding:3px 10px; font-size:13px; color:#374151; font-weight:600; text-align:right; white-space:nowrap; ", sep_style),
                max_bf_ha),
        tags$td(style = "padding:3px 10px; font-size:13px; color:#374151; font-weight:600; text-align:right; white-space:nowrap;",
                max_bf_h0),
        tags$td(style = "padding:3px 10px; font-size:13px; color:#374151; font-weight:600; text-align:right; white-space:nowrap;",
                max_bf_rat)
      )
    })

    j_vol_ha  <- prod(vapply(pred_vols, `[[`, numeric(1), "vol_ha"))
    j_vol_h0  <- prod(vapply(pred_vols, `[[`, numeric(1), "vol_h0"))

    # Two empty cells to preserve both vertical separator lines:
    # cols 1-3 (no border) | cols 4-5 (left + right border matching sep_style)
    el_a <- "padding:0; line-height:0; font-size:0; border:none;"
    el_b <- "padding:0; line-height:0; font-size:0; border:none; border-left:2px solid #e5e7eb; border-right:2px solid #e5e7eb;"
    empty_left5 <- function() tagList(
      tags$td(colspan = "3", style = el_a, ""),
      tags$td(colspan = "2", style = el_b, "")
    )
    sec_hdr <- function(...) {
      tags$td(..., style = "padding:5px 10px 3px; font-size:10px; color:#374151; font-weight:700; text-align:center; letter-spacing:0.04em; text-transform:uppercase; border-top:2px solid #e5e7eb;")
    }
    jval_style <- "padding:3px 10px 5px; font-size:13px; color:#1e40af; font-weight:700; text-align:right; white-space:nowrap; border-bottom:2px solid #e5e7eb;"

    joint_body <- if (n_pred > 1) {
      tags$tbody(
        tags$tr(
          empty_left5(),
          sec_hdr(colspan = "3", "Joint (all predictions)")
        ),
        tags$tr(
          empty_left5(),
          tags$td(style = jval_style,
                  if (isTRUE(j_vol_ha > 0)) fmt(1 / j_vol_ha, digits = 2) else "∞"),
          tags$td(style = jval_style,
                  if (isTRUE(j_vol_h0 > 0)) fmt(1 / j_vol_h0, digits = 2) else "∞"),
          tags$td(style = jval_style,
                  "∞")
        )
      )
    } else NULL

    per_pred_hdr <- tags$tr(
      empty_left5(),
      sec_hdr(colspan = "3", "Per Prediction")
    )

    div(style = "overflow-x:auto;",
      tags$table(style = "border-collapse:collapse; min-width:900px; width:100%;",
        tags$thead(
          tags$tr(
            tags$th(rowspan = "2", style = "padding:4px 10px 4px 0; font-size:11px; color:#374151; font-weight:700; vertical-align:bottom;", "Prediction"),
            tags$th(rowspan = "2", style = "padding:4px 10px 4px; font-size:11px; color:#374151; font-weight:700; vertical-align:bottom;", HTML("Alternative hypothesis (H<sub>A</sub>)")),
            tags$th(rowspan = "2", style = "padding:4px 10px 4px; font-size:11px; color:#374151; font-weight:700; vertical-align:bottom; white-space:nowrap;", "Null hypothesis (H₀)"),
            tags$th(
              colspan = "2",
              style = paste0("padding:4px 10px 4px; font-size:11px; color:#374151; font-weight:700; text-align:left; white-space:nowrap; ", sep_style),
              "Assumptions for Power Analysis"
            ),
            tags$th(
              colspan = "3",
              style = paste0("padding:4px 10px 4px; font-size:11px; color:#374151; font-weight:700; text-align:center; white-space:nowrap; ", sep_style),
              "Maximum Possible Bayes Factor"
            )
          ),
          tags$tr(
            tags$th(style = paste0("padding:0 10px 8px; font-size:11px; color:#374151; font-weight:600; text-align:left; ", sep_style), "Assumed θ_t"),
            tags$th(style = "padding:0 10px 8px; font-size:11px; color:#374151; font-weight:600; text-align:left;", "Assumed θ_c"),
            tags$th(style = paste0("padding:0 10px 8px; font-size:11px; color:#374151; font-weight:700; text-align:right; white-space:nowrap; ", sep_style), HTML("BF(H<sub>A</sub> vs UBM)")),
            tags$th(style = "padding:0 10px 8px; font-size:11px; color:#374151; font-weight:700; text-align:right; white-space:nowrap;", "BF(H₀ vs UBM)"),
            tags$th(style = "padding:0 10px 8px; font-size:11px; color:#374151; font-weight:700; text-align:right; white-space:nowrap;", HTML("BF(H<sub>A</sub> vs H<sub>0</sub>)"))
          )
        ),
        joint_body,
        do.call(tags$tbody, c(list(per_pred_hdr), rows))
      )
    )
  })

  hyp_obs_created <- reactiveValues()
  observe({
    req(n_cols_d())
    if (isolate(render_blocked())) return()
    n_pred <- max(1L, as.integer(n_cols_d()))
    for (i in seq_len(n_pred)) {
      local({
        ii <- i
        key <- paste0("hyp_obs_", ii)
        if (!is.null(hyp_obs_created[[key]])) return()
        hyp_obs_created[[key]] <- TRUE

        observeEvent(input[[paste0("hyp_p_ctrl_", ii)]], {
          v <- clamp01(input[[paste0("hyp_p_ctrl_", ii)]])
          if (!is.null(v) && !isTRUE(all.equal(v, stored[[paste0("col_", ii, "_p_ctrl")]]))) {
            stored[[paste0("col_", ii, "_p_ctrl")]] <- v
            invalidate_results()
          }
        }, ignoreInit = TRUE)

        observeEvent(input[[paste0("hyp_p_exp_", ii)]], {
          v <- clamp01(input[[paste0("hyp_p_exp_", ii)]])
          if (!is.null(v) && !isTRUE(all.equal(v, stored[[paste0("col_", ii, "_p_exp")]]))) {
            stored[[paste0("col_", ii, "_p_exp")]] <- v
            invalidate_results()
          }
        }, ignoreInit = TRUE)

        observeEvent(input[[paste0("hyp_h1_rel_", ii)]], {
          v <- input[[paste0("hyp_h1_rel_", ii)]]
          if (!is.null(v) && !identical(v, stored[[paste0("col_", ii, "_h1_relation")]])) {
            stored[[paste0("col_", ii, "_h1_relation")]] <- v
            invalidate_results()
          }
        }, ignoreInit = TRUE)

        observeEvent(input[[paste0("hyp_h1_ref_", ii)]], {
          v <- input[[paste0("hyp_h1_ref_", ii)]]
          if (!is.null(v) && !isTRUE(all.equal(v, stored[[paste0("col_", ii, "_h1_ref")]]))) {
            stored[[paste0("col_", ii, "_h1_ref")]] <- v
            invalidate_results()
          }
        }, ignoreInit = TRUE)
      })
    }
  })

  nf_bf_type_rv <- reactiveVal("ha_vs_ubm")
  observeEvent(input$nf_bf_type, { nf_bf_type_rv(input$nf_bf_type) }, ignoreInit = FALSE)

  output$nf_header <- renderUI({
    k <- max(1L, safe_num(as.integer(n_cols_d()), 1L))
    tab_header(
      paste0(if (outside_ha(k)) "Sample size for support" else "Sample size for power", ": One-sided hypotheses about two groups"),
      "Finds the number of participants per prediction at which the chosen probability reaches the target. Press Compute results to search.")
  })

  output$nf_criterion_ui <- renderUI({
    unblock_trigger()
    if (isolate(render_blocked())) return(NULL)
    n_cols  <- max(1L, safe_num(as.integer(input$n_cols), 1L))
    joint   <- n_cols > 1
    tau_txt <- { tv <- suppressWarnings(as.numeric(input$bf_threshold)); if (length(tv) == 1 && is.finite(tv)) paste0(" > τ = ", format(tv)) else " > τ" }
    lbl_ubm <- paste0(if (joint) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)", tau_txt)
    lbl_h0  <- paste0(if (joint) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)", tau_txt)
    radioButtons("nf_bf_type", "Competing hypotheses:",
      choiceNames  = list(
        tags$span(HTML(lbl_ubm), style = "font-size:13px;"),
        tags$span(HTML(lbl_h0),  style = "font-size:13px;")
      ),
      choiceValues = list("ha_vs_ubm", "ha_vs_h0"),
      selected = nf_bf_type_rv(), inline = TRUE
    )
  })

  pa_bf_type_rv <- reactiveVal("ha_vs_ubm")
  observeEvent(input$pa_bf_type, { pa_bf_type_rv(input$pa_bf_type) }, ignoreInit = FALSE)


  output$pa_criterion_ui <- renderUI({
    unblock_trigger()
    if (isolate(render_blocked())) return(NULL)
    n_cols  <- max(1L, safe_num(as.integer(input$n_cols), 1L))
    joint   <- n_cols > 1
    tau_txt <- { tv <- suppressWarnings(as.numeric(input$bf_threshold)); if (length(tv) == 1 && is.finite(tv)) paste0(" > τ = ", format(tv)) else " > τ" }
    lbl_ubm <- paste0(if (joint) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)", tau_txt)
    lbl_h0  <- paste0(if (joint) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)", tau_txt)
    radioButtons("pa_bf_type", "Competing hypotheses:",
      choiceNames  = list(
        tags$span(HTML(lbl_ubm), style = "font-size:13px;"),
        tags$span(HTML(lbl_h0),  style = "font-size:13px;")
      ),
      choiceValues = list("ha_vs_ubm", "ha_vs_h0"),
      selected = pa_bf_type_rv(), inline = TRUE
    )
  })

  output$all_warnings_ui <- renderUI({
    unblock_trigger()
    if (isolate(render_blocked())) return(NULL)
    n_pred     <- max(1L, safe_num(as.integer(confirmed_n_cols()), 1L))
    wiggle     <- safe_num(input$h1_wiggle, 0.0000000001)
    thr        <- input$bf_threshold %||% 10
    active_tab <- input$main_tabs %||% "hypotheses"

    if (is.na(thr) || !is.finite(thr) || thr <= 0) {
      return(div(style = "padding:6px 8px; background:#fef2f2; border:1px solid #fca5a5; border-radius:5px; font-size:11px; color:#991b1b;",
                 icon("triangle-exclamation"), " Please enter a valid BF threshold τ (must be > 0)."))
    }

    # Wrong-side warning
    bad <- vapply(seq_len(n_pred), function(c) {
      p_ctrl <- stored[[paste0("col_", c, "_p_ctrl")]]
      p_exp  <- stored[[paste0("col_", c, "_p_exp")]]
      h1_ref <- stored[[paste0("col_", c, "_h1_ref")]]
      rel    <- stored[[paste0("col_", c, "_h1_relation")]] %||% "≥"
      if (is.null(p_ctrl) || is.null(p_exp) || is.null(h1_ref)) return(FALSE)
      true_diff <- p_exp - p_ctrl
      if (identical(rel, "≥")) true_diff <= h1_ref + 1e-9 else true_diff >= h1_ref - 1e-9
    }, logical(1))
    wrong_side_div <- if (any(bad) && active_tab != "data_analysis") {
      tags$details(class = "wrong-side-warning",
          style = "margin-bottom:4px; padding:6px 8px; background:#f0f9ff; border:1px solid #bae6fd; border-radius:5px; font-size:11px; color:#0c4a6e;",
        tags$summary(style = "cursor:pointer; font-weight:600;", icon("circle-info"), " Not a power analysis"),
        HTML(paste0(" (prediction",
                    if (sum(bad) > 1) "s" else "", " ",
                    paste(which(bad), collapse = ", "),
                    "): the assumed θ_t − θ_c lies outside H<sub>A</sub>. The results show how likely the data are to support H<sub>A</sub> (Bayes factor support) or to reach significance although H<sub>A</sub> is false."))
      )
    } else NULL

    # Tau warning
    vols <- vapply(seq_len(n_pred), function(i) {
      rel <- stored[[paste0("col_", i, "_h1_relation")]] %||% "≥"
      ref <- stored[[paste0("col_", i, "_h1_ref")]]      %||% 0
      h1r <- shift_ref_by_wiggle(ref, rel, wiggle)
      ha_prior_vol_two_group(h1r, rel)
    }, numeric(1))
    joint_vol <- prod(vols)

    vols_h0 <- vapply(seq_len(n_pred), function(i) {
      rel <- stored[[paste0("col_", i, "_h1_relation")]] %||% "≥"
      ref <- stored[[paste0("col_", i, "_h1_ref")]]      %||% 0
      h0_rel <- if (identical(rel, "≥")) "≤" else "≥"
      ha_prior_vol_two_group(ref, h0_rel)
    }, numeric(1))
    joint_vol_h0 <- prod(vols_h0)

    bf_type <- if (identical(active_tab, "power_analysis")) {
      input$pa_bf_type %||% "ha_vs_ubm"
    } else {
      input$nf_bf_type %||% "ha_vs_ubm"
    }
    joint     <- n_pred > 1
    use_ratio <- identical(bf_type, "ha_vs_h0")
    max_bf    <- if (use_ratio) Inf else { if (joint_vol > 0) 1 / joint_vol else Inf }
    tau_ok    <- thr <= max_bf

    tau_div <- if (!tau_ok && active_tab %in% c("power_analysis", "sample_size")) {
      crit_lbl <- if (use_ratio) {
        if (joint) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)"
      } else {
        if (joint) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)"
      }
      vol_needed <- if (use_ratio) {
        joint_vol_h0 / (joint_vol_h0 + thr * joint_vol)
      } else {
        1 / (thr * joint_vol)
      }
      vol_last    <- vols[n_pred]
      last_rel    <- stored[[paste0("col_", n_pred, "_h1_relation")]] %||% "≥"
      last_ref    <- stored[[paste0("col_", n_pred, "_h1_ref")]]      %||% 0
      last_ref_wg <- shift_ref_by_wiggle(last_ref, last_rel, wiggle)
      k_more <- if (use_ratio) {
        vol_h0_last    <- vols_h0[n_pred]
        per_pred_ratio <- if (vol_last > 0) vol_h0_last / vol_last else 0
        if (per_pred_ratio > 1) {
          target_k <- ceiling(log(thr * joint_vol / joint_vol_h0) / log(per_pred_ratio))
          if (is.finite(target_k) && target_k >= 1) as.integer(target_k) else NA_integer_
        } else NA_integer_
      } else {
        if (vol_last > 0 && vol_last < 1) ceiling(log(vol_needed) / log(vol_last)) else NA_integer_
      }
      round_ge <- function(x) sign(x) * ceiling(abs(x) * 100) / 100
      round_le <- function(x) floor(x * 100) / 100
      single_cond <- if (identical(last_rel, "≥")) {
        ref_min  <- if (vol_needed <= 0.5) 1 - sqrt(2 * vol_needed) else -sqrt(2 * (1 - vol_needed))
        ref_disp <- round_ge(ref_min)
        if (ref_disp >= -1 && ref_disp <= 1) {
          primary <- paste0("θ_t − θ_c ≥ ", ref_disp)
          if (ref_disp != 0) paste0(primary, " or θ_t − θ_c ≤ ", -ref_disp) else primary
        } else NULL
      } else {
        ref_max  <- if (vol_needed <= 0.5) sqrt(2 * vol_needed) - 1 else sqrt(2 * (1 - vol_needed))
        ref_disp <- round_le(ref_max)
        if (ref_disp >= -1 && ref_disp <= 1) {
          primary <- paste0("θ_t − θ_c ≤ ", ref_disp)
          if (ref_disp != 0) paste0(primary, " or θ_t − θ_c ≥ ", -ref_disp) else primary
        } else NULL
      }
      last_desc   <- if (identical(last_rel, "≥")) paste0("θ_t − θ_c ≥ ", round(last_ref_wg, 2))
                     else                           paste0("θ_t − θ_c ≤ ", round(last_ref_wg, 2))
      repeat_hint <- if (!is.na(k_more) && k_more >= 1 && k_more <= 20)
        paste0(k_more, " more prediction(s) like the last one (", last_desc, ")") else NULL
      hint_body <- if (!is.null(repeat_hint) && !is.null(single_cond) && isTRUE(k_more > 1))
        paste0(" To reach τ you could add ", repeat_hint,
               ". Alternatively, for example, one additional prediction with ", single_cond, " (or more extreme) would also suffice.")
      else if (!is.null(repeat_hint)) paste0(" To reach τ you could add ", repeat_hint, ".")
      else if (!is.null(single_cond)) paste0(" One additional prediction with ", single_cond, " (or more extreme) would reach τ.")
      else ""
      tags$details(id = "tau_warning", class = "tau-warning",
          style = "margin-bottom:4px; padding:6px 8px; background:#fef2f2; border:1px solid #fca5a5; border-radius:5px; font-size:11px; color:#991b1b;",
        tags$summary(style = "cursor:pointer; font-weight:600;", icon("triangle-exclamation"), " τ cannot be reached"),
        HTML(paste0(" τ = ", fmt(thr), " exceeds the maximum possible ", crit_lbl, " of ", fmt(max_bf, digits = 4),
                    ". No sample size will reach this target for this hypothesis pair.", hint_body))
      )
    } else NULL

    # Conventional test rule: all tests significant (conjunction) needs no alpha correction;
    # at least one test significant (disjunction) does (familywise error rate).
    rule_any <- identical(input$conv_rule, "any")
    note_style <- "margin-bottom:4px; padding:6px 8px; background:#f0f9ff; border:1px solid #bae6fd; border-radius:5px; font-size:11px; color:#0c4a6e;"
    bonf_div <- if (n_pred > 1 && active_tab %in% c("power_analysis", "sample_size")) {
      if (rule_any) {
        tags$details(class = "bonferroni-note", style = note_style,
          tags$summary(style = "cursor:pointer; font-weight:600;", icon("circle-info"), " Disjunction and the error rate"),
          HTML(paste0(" Every test is another chance to reject the joint null, so the familywise Type I error rate grows with k",
                      if (isTRUE(input$use_bonferroni)) "; Bonferroni (α/k) is ticked to keep it at α (<a href='https://doi.org/10.1007/s11229-021-03276-4' target='_blank' rel='noopener' style='color:inherit; text-decoration:underline;'>Rubin, 2021</a>)."
                      else paste0(": without correction it is 1 &minus; (1 &minus; α)<sup>k</sup> ", "(<a href='https://doi.org/10.1007/s11229-021-03276-4' target='_blank' rel='noopener' style='color:inherit; text-decoration:underline;'>Rubin, 2021</a>)", "."),
                      " Bayes factor results are unchanged: they always refer to all predictions holding jointly.")))
      } else if (isTRUE(input$use_bonferroni)) {
        tags$details(class = "bonferroni-note", style = note_style,
          tags$summary(style = "cursor:pointer; font-weight:600;", icon("circle-info"), " Bonferroni is not needed here"),
          HTML(" Conventional power is for an all-tests-significant (conjunction) test: the joint null is rejected only if every test is significant, so the Type I error rate stays at α without any correction (<a href='https://doi.org/10.1007/s11229-021-03276-4' target='_blank' rel='noopener' style='color:inherit; text-decoration:underline;'>Rubin, 2021</a>)."))
      } else NULL
    } else NULL

    if (is.null(wrong_side_div) && is.null(tau_div) && is.null(bonf_div)) return(NULL)
    div(
      div(class = "sidebar-section-title", "Warnings"),
      wrong_side_div,
      tau_div,
      bonf_div,
      div(class = "sidebar-divider")
    )
  })

  output$nf_ha_vol_ui <- renderUI({
    unblock_trigger()
    if (isolate(render_blocked())) return(NULL)
    n_pred <- max(1L, safe_num(as.integer(confirmed_n_cols()), 1L))
    wiggle <- safe_num(input$h1_wiggle, 0.0000000001)
    thr    <- input$bf_threshold %||% 10

    vols <- vapply(seq_len(n_pred), function(i) {
      rel <- stored[[paste0("col_", i, "_h1_relation")]] %||% "≥"
      ref <- stored[[paste0("col_", i, "_h1_ref")]]      %||% 0
      h1r <- shift_ref_by_wiggle(ref, rel, wiggle)
      ha_prior_vol_two_group(h1r, rel)
    }, numeric(1))

    joint_vol <- prod(vols)

    # Also compute joint H₀ volume for the ha_vs_h0 criterion
    vols_h0 <- vapply(seq_len(n_pred), function(i) {
      rel <- stored[[paste0("col_", i, "_h1_relation")]] %||% "≥"
      ref <- stored[[paste0("col_", i, "_h1_ref")]]      %||% 0
      h0_rel <- if (identical(rel, "≥")) "≤" else "≥"
      ha_prior_vol_two_group(ref, h0_rel)
    }, numeric(1))
    joint_vol_h0 <- prod(vols_h0)

    active_tab <- input$main_tabs %||% "hypotheses"
    bf_type <- if (identical(active_tab, "power_analysis")) {
      input$pa_bf_type %||% "ha_vs_ubm"
    } else {
      input$nf_bf_type %||% "ha_vs_ubm"
    }
    joint     <- n_pred > 1
    use_ratio <- identical(bf_type, "ha_vs_h0")

    # BF(Ha vs H0) has no finite prior-based ceiling — it grows with N when true effect is in Ha
    max_bf <- if (use_ratio) Inf else { if (joint_vol > 0) 1 / joint_vol else Inf }
    tau_ok <- thr <= max_bf

    crit_lbl <- if (use_ratio) {
      if (joint) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)"
    } else {
      if (joint) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)"
    }

    lbl_ha  <- if (joint) "jH<sub>A</sub> vs. UBM" else "H<sub>A</sub> vs. UBM"
    lbl_h0  <- if (joint) "jH₀ vs. UBM" else "H₀ vs. UBM"
    lbl_rat <- if (joint) "jH<sub>A</sub> vs. jH<sub>0</sub>" else "H<sub>A</sub> vs. H<sub>0</sub>"
    max_ha  <- if (joint_vol > 0) fmt(1 / joint_vol, digits = 4) else "∞"
    max_h0  <- if (joint_vol_h0 > 0) fmt(1 / joint_vol_h0, digits = 4) else "∞"
    max_rat <- "∞"  # BF(Ha vs H0) grows without bound as N → ∞ when true effect is in Ha

    bf_trow <- function(lbl, val, highlight = FALSE) {
      if (highlight) {
        tags$tr(style = "background:#dbeafe; border-radius:4px;",
          tags$td(style = "padding:4px 8px; font-size:12px; color:#1e40af; font-weight:600;", HTML(lbl)),
          tags$td(style = "padding:4px 8px; font-size:12px; color:#1e40af; font-weight:700; text-align:right;", val)
        )
      } else {
        tags$tr(
          tags$td(style = "padding:4px 8px; font-size:12px; color:#374151;", HTML(lbl)),
          tags$td(style = "padding:4px 8px; font-size:12px; color:#374151; font-weight:600; text-align:right;", val)
        )
      }
    }

    bf_table <- tags$table(
      style = "border-collapse:collapse; width:100%; margin-top:4px; margin-bottom:2px;",
      tags$caption(
        style = "text-align:left; font-size:10px; font-weight:700; color:#374151; text-transform:uppercase; letter-spacing:0.05em; padding-bottom:4px; caption-side:top; white-space:nowrap;",
        "Maximum possible Bayes factor"
      ),
      tags$tbody(
        bf_trow(lbl_ha,  max_ha,  highlight = !use_ratio),
        bf_trow(lbl_h0,  max_h0,  highlight = FALSE),
        bf_trow(lbl_rat, max_rat, highlight = use_ratio)
      )
    )

    bf_table
  })

  output$nf_bf_violin <- renderPlot({
    d    <- nf_bf_data_rv()
    req(!is.null(d))
    joint <- d$pred_idx > 1
    sel   <- input$nf_bf_plot_type %||% "ha_vs_ubm"
    if (sel == "h0_vs_ubm")
      make_gg_violin(d$log_h0,    if (joint) "BF(jH<sub>0</sub> vs UBM)" else "BF(H<sub>0</sub> vs UBM)",
                     "#cbd5e1", "#334155", d$log_thr,
                     exact_pct_above = d$exact_h0_ubm,   exact_median_log10 = d$med_log10_h0)
    else if (sel == "ha_vs_h0")
      make_gg_violin(d$log_ratio, if (joint) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)",
                     "#fef3c7", "#78350f", d$log_thr,
                     exact_pct_above = d$exact_ha_h0,    exact_median_log10 = d$med_log10_ratio)
    else
      make_gg_violin(d$log_ha,    if (joint) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)",
                     "#ccfbf1", "#0b5c55", d$log_thr,
                     exact_pct_above = d$exact_ha_ubm,   exact_median_log10 = d$med_log10_ha)
  }, res = 110)
  
  init_column_defaults <- function() {
    n_cols_val <- suppressWarnings(as.integer(input$n_cols %||% NA_integer_))
    n_rows_val <- suppressWarnings(as.integer(input$n_rows %||% 1L))
    req(isTRUE(is.finite(n_cols_val)) && n_cols_val >= 1)
    if (!isTRUE(is.finite(n_rows_val)) || n_rows_val < 1) n_rows_val <- 1L

    for (c in seq_len(n_cols_val)) {
      if (is.null(stored[[paste0("col_", c, "_h1_relation")]])) stored[[paste0("col_", c, "_h1_relation")]] <- "≥"
      if (is.null(stored[[paste0("col_", c, "_h1_ref")]]))      stored[[paste0("col_", c, "_h1_ref")]]      <- 0
      if (is.null(stored[[paste0("col_", c, "_p_ctrl")]]))      stored[[paste0("col_", c, "_p_ctrl")]]      <- input$set_all_p_ctrl
      if (is.null(stored[[paste0("col_", c, "_p_exp")]]))       stored[[paste0("col_", c, "_p_exp")]]       <- input$set_all_p_exp
    }
    
    for (r in seq_len(n_rows_val)) {
      if (is.null(stored[[paste0("N_", r)]])) stored[[paste0("N_", r)]] <- default_N_value(r)
    }
  }
  
  invalidate_results <- function() {
    results_valid(FALSE)
    nf_results_valid(FALSE)
    if (isTRUE(isolate(has_results()))) {
      shinyjs::runjs("(function(){
        var sw = document.getElementById('stale_warning');
        if (!sw) return;
        sw.style.display = 'flex';
        sw.style.animation = 'none';
        void sw.offsetHeight;
        sw.style.animation = 'blink5 2.5s step-start 1 forwards';
      })()")
    }
  }

  blink_stale <- function(id) {
    shinyjs::runjs(sprintf("(function(){
      var sw = document.getElementById('%s');
      if (!sw || sw.style.display === 'none') return;
      sw.style.animation = 'none';
      void sw.offsetHeight;
      sw.style.animation = 'blink5 2.5s step-start 1 forwards';
    })()", id))
  }

  observe({
    if (isTRUE(has_results()) && !isTRUE(results_valid())) {
      shinyjs::show("stale_warning")
    } else {
      shinyjs::hide("stale_warning")
    }
  })


  observeEvent(input$nf_bf_type, {
    if (!is.null(nf_result_rv())) {
      nf_results_valid(FALSE)
      blink_stale("nf_stale_warning")
    }
  }, ignoreInit = TRUE)

  observeEvent(list(input$nf_target, input$nf_max_n), {
    if (!is.null(nf_result_rv())) {
      nf_results_valid(FALSE)
      blink_stale("nf_stale_warning")
    }
  }, ignoreInit = TRUE)

  observeEvent(input$main_tabs, {
    tab <- input$main_tabs
    session$sendCustomMessage("hide_computing_overlay", list())
    if (identical(tab, "hypotheses")) {
      shinyjs::runjs("(function(){
        var el = document.getElementById('tau_warning');
        if (!el) return;
        el.style.animation = 'none';
        void el.offsetHeight;
        el.style.animation = 'blink5 2.5s step-start 1 forwards';
      })();")
    }
    if (identical(tab, "power_analysis") &&
        isTRUE(has_results()) && !isTRUE(results_valid())) {
      blink_stale("stale_warning")
    }
    if (identical(tab, "sample_size") &&
        !is.null(nf_result_rv()) && !isTRUE(nf_results_valid())) {
      blink_stale("nf_stale_warning")
    }
  }, ignoreInit = TRUE)

  get_row_sim <- function(id) {
    if (!is.null(row_sim_results[[id]])) row_sim_results[[id]] else NULL
  }
  
  get_effective_hypotheses <- function(c) {
    h1_relation <- stored[[paste0("col_", c, "_h1_relation")]] %||% "≥"
    theta_0     <- stored[[paste0("col_", c, "_h1_ref")]]      %||% 0
    wiggle      <- safe_num(input$h1_wiggle, 0.0000000001)
    h0_relation <- if (identical(h1_relation, "≥")) "≤" else "≥"
    h0_ref      <- theta_0   # H₀: θ ≤ θ₀
    h1_ref      <- theta_0 + if (identical(h1_relation, "≥")) wiggle else -wiggle  # H<sub>A</sub>: θ ≥ θ₀+ε
    list(
      h0_relation = h0_relation,
      h0_ref      = h0_ref,
      h1_relation = h1_relation,
      h1_ref      = h1_ref
    )
  }
  
  # Extract all reactive state needed for a row into a plain list so it can be
  # passed to a parallel worker (which has no access to reactive context).
  extract_row_params <- function(r) {
    n_cols <- input$n_cols
    w_tol  <- 10 ^ safe_num(as.numeric(input$w_tol_exp), -6)
    alpha  <- safe_num(input$alpha, 0.05)
    use_bonferroni <- isTRUE(input$use_bonferroni)
    n_value <- stored[[paste0("N_", r)]]

    cols <- lapply(seq_len(n_cols), function(c) {
      hyp <- get_effective_hypotheses(c)
      list(
        p_ctrl     = stored[[paste0("col_", c, "_p_ctrl")]],
        p_exp      = stored[[paste0("col_", c, "_p_exp")]],
        h0_ref     = hyp$h0_ref,
        h0_relation = hyp$h0_relation,
        h1_ref     = hyp$h1_ref,
        h1_relation = hyp$h1_relation,
        alpha_eff  = if (use_bonferroni) alpha / n_cols else alpha
      )
    })

    list(
      r              = r,
      n_value        = n_value,
      n_cols         = n_cols,
      log_thr        = log(input$bf_threshold),
      n_draw         = max(0L, as.integer(2000L)),
      w_tol          = w_tol,
      conv_h         = as.numeric(input$conv_h),
      quad_G         = input$quad_G,
      alpha          = alpha,
      use_bonferroni = use_bonferroni,
      conv_rule      = input$conv_rule %||% "all",
      cols           = cols
    )
  }

  simulate_all_rows <- function() {
    init_column_defaults()

    n_rows <- input$n_rows

    # Extract all reactive state before spawning workers.
    all_params <- lapply(seq_len(n_rows), extract_row_params)

    use_par <- isTRUE(input$use_parallel)
    n_cores <- if (use_par) max(1L, min(parallel::detectCores(logical = FALSE) - 1L, n_rows)) else 1L

    results <- if (use_par && n_cores > 1) {
      par_lapply(all_params, compute_row_from_params, n_cores, .worker_fns)
    } else {
      lapply(all_params, compute_row_from_params)
    }


    for (r in seq_len(n_rows)) {
      row_sim_results[[paste0("row_sim_", r)]] <- results[[r]]
    }

    has_results(TRUE)
    results_valid(TRUE)
    session$sendCustomMessage("restore_scroll_rows", list())
  }
  
  sync_column_inputs <- function(c, skip_prefix = NULL) {
    updateNumericInput(session, paste0("hyp_p_ctrl_", c), value    = stored[[paste0("col_", c, "_p_ctrl")]])
    updateNumericInput(session, paste0("hyp_p_exp_",  c), value    = stored[[paste0("col_", c, "_p_exp")]])
    updateSelectInput( session, paste0("hyp_h1_rel_", c), selected = stored[[paste0("col_", c, "_h1_relation")]])
    updateNumericInput(session, paste0("hyp_h1_ref_", c), value    = stored[[paste0("col_", c, "_h1_ref")]])
  }
  
  # "Power" is only meaningful if the assumed true effect lies inside H_A for
  # every prediction. As soon as one prediction's true theta_t - theta_c is on
  # the H_0 side (same test as the wrong-side warning), the same quantity is
  # no longer a power but just how much Bayes factor support the data give H_A.
  outside_ha <- function(n_pred) {
    outside <- vapply(seq_len(max(1L, as.integer(n_pred))), function(c) {
      p_ctrl <- stored[[paste0("col_", c, "_p_ctrl")]]
      p_exp  <- stored[[paste0("col_", c, "_p_exp")]]
      h1_ref <- stored[[paste0("col_", c, "_h1_ref")]]
      rel    <- stored[[paste0("col_", c, "_h1_relation")]] %||% "≥"
      if (is.null(p_ctrl) || is.null(p_exp) || is.null(h1_ref)) return(FALSE)
      true_diff <- p_exp - p_ctrl
      if (identical(rel, "≥")) true_diff <= h1_ref + 1e-9 else true_diff >= h1_ref - 1e-9
    }, logical(1))
    any(outside)
  }
  bf_metric_name   <- function(n_pred) if (outside_ha(n_pred)) "Bayes factor support" else "Bayes factor power"

  # Legend wording for the Bayes factor line: when the assumed effect lies outside H_A it is a probability, say so.
  bf_legend_name <- function(n_pred) {
    if (!outside_ha(n_pred)) return(bf_metric_name(n_pred))
    paste0("Probability BF(", if (n_pred > 1) "jHA" else "HA", " vs UBM) > ", fmt(input$bf_threshold))
  }
  # Name of the frequentist number: Conventional power while every theta is inside H_A,
  # otherwise a neutral description (flag_n: how many predictions decide the switch).
  # upto = TRUE (result cards, which are cumulative): name the tests the number refers to.
  freq_metric_name <- function(n_pred, flag_n = n_pred, upto = FALSE, html = FALSE, outside = outside_ha(flag_n)) {
    rule_any <- identical(input$conv_rule, "any")
    inside   <- !outside
    if (n_pred <= 1) return(if (inside) "Power: test significant" else "Probability test significant")
    head <- if (inside) "Power: " else "Probability "
    what <- if (rule_any) "at least one of first " else "all of first "
    if (html) return(paste0(head, if (rule_any) "at least one test significant" else "all tests significant",
                            "<br><span style='font-weight:400;'>(Predictions 1 to ", n_pred, ")</span>"))
    paste0(head, what, if (upto) n_pred else "k", " tests significant")
  }
  freq_full_name   <- function(n_pred, upto = FALSE) {
    if (outside_ha(n_pred)) return(freq_metric_name(n_pred, upto = upto))
    if (identical(input$conv_rule, "any")) "Power (at least one test significant)" else "Conventional power (all tests significant)"
  }
  prob_axis_name   <- function(n_pred) if (outside_ha(n_pred)) "Probability" else "Power"

  # Explains the zigzag of the power curve under disjunction + Bonferroni (shown below the plots).
  disjunction_note <- function() {
    if (!identical(input$conv_rule, "any") || !isTRUE(input$use_bonferroni)) return(NULL)
    div(style = "margin-top:8px; padding:6px 10px; background:#f0f9ff; border:1px solid #bae6fd; border-radius:6px; font-size:12px; color:#0c4a6e;",
        HTML(paste0("&#9432; <strong>Why the curve zigzags.</strong> With Bonferroni, each test runs at the level &alpha;/k. ",
                    "Counts are whole numbers, so a test is significant only from a whole number of successes on. ",
                    "When k grows so far that one more success is needed, the power of a single test drops, and so does the curve.")))
  }

  # Tell the browser whether the labels should say power or support.
  observe({
    n <- input$n_cols
    if (is.null(n) || !is.finite(n) || n < 1) return()
    session$sendCustomMessage("power_wording", list(support = outside_ha(as.integer(n))))
  })

  sync_all_columns <- function() {
    req(input$n_cols)
    req(is.finite(input$n_cols) && input$n_cols >= 1)
    for (c in seq_len(max(1L, as.integer(safe_num(input$n_cols, 1L))))) sync_column_inputs(c)
    session$sendCustomMessage("restore_scroll_rows", list())
  }
  
  output$status_notice <- renderUI({
    NULL
  })

  # Debounced grid dimensions — UI only reacts 400 ms after the user stops typing.
  n_rows_d <- debounce(reactive({
    v <- input$n_rows; req(is.finite(v) && v >= 1); v
  }), 400)
  n_cols_d <- debounce(reactive({
    v <- input$n_cols; req(is.finite(v) && v >= 1); v
  }), 400)

  confirmed_n_cols <- reactiveVal(NULL)
  confirmed_n_rows <- reactiveVal(NULL)
  observe({
    v <- n_cols_d()
    if (!is.null(v) && !identical(isolate(confirmed_n_cols()), v)) confirmed_n_cols(v)
  })
  observe({
    v <- n_rows_d()
    if (!is.null(v) && !identical(isolate(confirmed_n_rows()), v)) confirmed_n_rows(v)
  })


  output$card_grid_header <- renderUI({
    req(n_rows_d(), n_cols_d())
    div(
      class = "dashboard-shell",
      div(
        class = "dashboard-header",
        div(class = "dashboard-title", paste0(if (outside_ha(max(1L, as.integer(n_cols_d())))) "Support" else "Power", ": One-sided hypotheses about two groups"), info_tip("Results involve several numerical approximations: quadrature for BF integrals, pruning of negligible-probability outcomes, and a convolution grid for joint distributions (all configurable under Advanced). The power of the conventional significance test is computed with a normal approximation. Press Compute results to update."))
      )
    )
  })

  output$card_grid_empty_state <- renderUI({
    if (!has_results()) {
      div(class = "results-empty-state", style = "margin-bottom: 1rem;",
        icon("circle-info"),
        " Adjust the settings as needed, then click ",
        tags$strong("Compute results"), " to generate results."
      )
    }
  })

  # Row-list shell: only rebuilds when number of rows changes.
  output$card_grid <- renderUI({
    req(n_rows_d())
    isolate(init_column_defaults())

    tagList(
      uiOutput("card_grid_empty_state"),
      div(id = "card-rows-wrap",
        {
          n_rows <- n_rows_d()
          lapply(seq_len(n_rows), function(r)
            div(class = "row-container",
              uiOutput(paste0("n_side_", r)),
              uiOutput(paste0("card_row_", r))
            )
          )
        }
      )
    )
  })

  # Per-row renders: each rebuilds independently when its row's data changes.
  # The row-side (N input + total) is a separate output so it never re-renders
  # due to hypothesis or results changes — preventing mid-edit value resets.
  # The row outputs are (re)defined only when the size of the grid really changes. reactiveVal ignores an identical
  # value, so pressing Compute no longer rebuilds all cards once before the results are there.
  grid_dims <- reactiveVal(NULL)
  observe({
    req(n_rows_d(), n_cols_d(), grid_render_ok())
    grid_dims(c(n_rows_d(), confirmed_n_rows() %||% n_rows_d(), confirmed_n_cols() %||% n_cols_d()))
  })
  observe({
    dims <- req(grid_dims())
    n_rows <- dims[[2]]
    n_cols <- dims[[3]]

    for (r in seq_len(n_rows)) {
      local({
        rr <- r

        # Side panel: registered only once so re-assigning the observe never
        # resets the N input. Only re-renders when restore_n_trigger increments.
        if (is.null(n_side_registered[[paste0("n_side_", rr)]])) {
          n_side_registered[[paste0("n_side_", rr)]] <- TRUE
          output[[paste0("n_side_", rr)]] <- renderUI({
            restore_n_trigger()
            div(
              class = "row-side",
              div(
                class = "n-input",
                numericInput(
                  inputId = paste0("N_", rr),
                  label   = paste0("N per group — Scenario ", rr),
                  value   = isolate(stored[[paste0("N_", rr)]]),
                  min     = 1
                )
              ),
              uiOutput(paste0("n_total_", rr)),
              div(
                class = "row-controls",
                actionButton(
                  inputId = paste0("show_plot_", rr),
                  label   = tagList(icon("chart-line"), " Show plot"),
                  class   = "btn btn-outline-secondary btn-sm"
                )
              )
            )
          })
        }

        output[[paste0("n_total_", rr)]] <- renderUI({
          current_n <- stored[[paste0("N_", rr)]]
          total <- if (!is.null(current_n) && is.finite(current_n))
            as.numeric(current_n) * 2 * as.numeric(n_cols) else "—"
          div(
            class = "n-total-display",
            div(class = "summary-pill",
                div(class = "summary-pill-label", "Total participants"),
                div(class = "summary-pill-value", total))
          )
        })

        # Cards panel: re-renders on results or hypothesis changes.
        output[[paste0("card_row_", rr)]] <- renderUI({
          results_display_version()
          unblock_trigger()
          if (isolate(render_blocked())) return(NULL)
          init_column_defaults()

          h1_wiggle_val    <- safe_num(isolate(input$h1_wiggle), 0.0000000001)
          bf_threshold_val <- isolate(input$bf_threshold)
          pa_bf_type_val   <- input$pa_bf_type %||% "ha_vs_ubm"
          results_valid_val <- isolate(results_valid())
          row_obj <- if (results_valid_val) get_row_sim(paste0("row_sim_", rr)) else NULL

          # one check over all k predictions per row, not one per card (k x k reads were the slowest part of drawing)
          outside_all <- outside_ha(n_cols)

          cards <- lapply(seq_len(n_cols), function(c) {
            sim_obj <- NULL
            if (!is.null(row_obj) && length(row_obj$summaries) >= c) sim_obj <- row_obj$summaries[[c]]

            make_card(
              id_prefix = paste0("cell_", rr, "_", c),
              title = paste("Prediction", c),
              p_ctrl_value = stored[[paste0("col_", c, "_p_ctrl")]],
              p_exp_value  = stored[[paste0("col_", c, "_p_exp")]],
              h1_relation  = stored[[paste0("col_", c, "_h1_relation")]],
              h1_ref       = stored[[paste0("col_", c, "_h1_ref")]],
              offset       = h1_wiggle_val,
              power_value  = if (!is.null(row_obj)) row_obj$power_values[c] else NA_real_,
              freq_label   = freq_metric_name(c, n_cols, upto = TRUE, html = TRUE, outside = outside_all),
              mean_bf_h0   = if (!is.null(sim_obj)) sim_obj$mean_bf_h0   else NA_real_,
              mean_bf_ha   = if (!is.null(sim_obj)) sim_obj$mean_bf_ha   else NA_real_,
              mean_bf_ratio = if (!is.null(sim_obj)) sim_obj$mean_bf_ratio else NA_real_,
              median_bf_h0  = if (!is.null(sim_obj)) sim_obj$median_bf_h0  else NA_real_,
              median_bf_ha  = if (!is.null(sim_obj)) sim_obj$median_bf_ha  else NA_real_,
              median_bf_ratio = if (!is.null(sim_obj)) sim_obj$median_bf_ratio else NA_real_,
              comp_mean_bf_h0 = if (!is.null(sim_obj)) sim_obj$comp_mean_bf_h0 else NA_real_,
              comp_mean_bf_ha = if (!is.null(sim_obj)) sim_obj$comp_mean_bf_ha else NA_real_,
              comp_mean_bf_ratio = if (!is.null(sim_obj)) sim_obj$comp_mean_bf_ratio else NA_real_,
              comp_median_bf_h0 = if (!is.null(sim_obj)) sim_obj$comp_median_bf_h0 else NA_real_,
              comp_median_bf_ha = if (!is.null(sim_obj)) sim_obj$comp_median_bf_ha else NA_real_,
              comp_median_bf_ratio = if (!is.null(sim_obj)) sim_obj$comp_median_bf_ratio else NA_real_,
              prop_above_threshold       = if (!is.null(sim_obj)) sim_obj$prop_above_threshold       else NA_real_,
              prop_above_threshold_ratio = if (!is.null(sim_obj)) sim_obj$prop_above_threshold_ratio else NA_real_,
              pa_bf_type   = pa_bf_type_val,
              n_conditions = c,
              bf_threshold = bf_threshold_val
            )
          })

          div(class = "scroll-row", cards_html(cards))
        })
      })
    }
  })
  observe({
    req(n_cols_d(), n_rows_d())
    if (isolate(render_blocked())) return()
    init_column_defaults()
  })
  
  observe({
    req(input$h1_wiggle)
    if (input$h1_wiggle <= 0) {
      updateNumericInput(session, "h1_wiggle", value = 0.0000000001)
    }
  })
  
  observe({
    req(input$alpha)
    if (input$alpha <= 0 || input$alpha >= 1) { updateNumericInput(session, "alpha", value = 0.05); session$sendCustomMessage("shake_input", list(id="alpha")) }
  })

  observe({
    v <- input$n_cols
    if (is.null(v) || !is.finite(v)) return()  # empty field mid-typing: wait, don't clobber
    if (v < 1)                  { updateNumericInput(session, "n_cols", value = 1); session$sendCustomMessage("shake_input", list(id="n_cols")) }
    else if (v != round(v))     { updateNumericInput(session, "n_cols", value = max(1L, round(v))); session$sendCustomMessage("shake_input", list(id="n_cols")) }
  }, priority = 1000)

  # Compute-time-estimate threshold shared by the modal, its live status
  # display, and the auto-close/proceed logic below.
  grid_time_threshold <- 85000

  # TRUE while the large-k confirmation modal is open.
  render_blocked <- reactiveVal(FALSE)

  # Incremented only on confirmation (reduce-to-safe or proceed). Gated
  # renderers take a reactive dependency on this value so they re-render after
  # confirmation, but they check render_blocked via isolate() so that *setting*
  # render_blocked=TRUE (modal appears) does NOT trigger a re-render. The net
  # effect: background content is frozen while the modal is showing.
  unblock_trigger <- reactiveVal(0L)

  # Tracks the largest k²×scenarios the user has explicitly confirmed, so that
  # we don't re-show the modal for the same (or smaller) combination after the
  # user already said "proceed."
  last_confirmed_est <- reactiveVal(grid_time_threshold)

  # Gate used by all expensive renderUI blocks. Returns FALSE (block) exactly
  # while render_blocked is TRUE — no dependency on input$n_cols or n_rows.
  grid_render_ok <- reactive({ !render_blocked() })

  grid_render_blocked_ui <- function() {
    div(style = "padding:24px; color:#78350f; background:#fffbeb; border:1px solid #fde68a; border-radius:8px;",
        "Waiting for confirmation of the large predictions × scenarios combination above.")
  }

  observe({
    n_k <- input$n_cols
    n_r <- input$n_rows
    if (is.null(n_k) || is.null(n_r) || !is.finite(n_k) || !is.finite(n_r)) return()
    # Per-scenario compute time scales roughly quadratically in k (empirically
    # ~7e-4 * k^2 seconds per scenario at default settings, single core — the
    # two-group app's O(N^2) outcome-pair enumeration makes this ~1.5x more
    # expensive per k^2 unit than the one-group app), and linearly in the
    # number of scenarios. k^2 * n_r is a simple proxy for that (worst-case,
    # single-core, sequential estimate) — using k alone or a plain k * n_r
    # product badly underestimates the actual cost. Threshold 85000
    # corresponds to roughly a minute worst-case.
    time_estimate <- (n_k ^ 2) * n_r
    if (time_estimate > grid_time_threshold && time_estimate > isolate(last_confirmed_est())) {
      render_blocked(TRUE)   # flip gate BEFORE showModal so renderers see it immediately
      showModal(modalDialog(
        title = "Large number of predictions × scenarios",
        paste0("You have ", n_k, " prediction", if (n_k != 1) "s" else "",
               " and ", n_r, " scenario", if (n_r != 1) "s" else "",
               ". This combination can take a long time to compute and render, ",
               "and the app may appear unresponsive while it works."),
        div(style = "display:flex; gap:16px; margin-top:12px; align-items:flex-end;",
          numericInput("n_cols_modal_edit", "Predictions (k)", value = n_k, min = 1, step = 1, width = "140px"),
          numericInput("n_rows_modal_edit", "Scenarios",       value = n_r, min = 1, step = 1, width = "140px")
        ),
        uiOutput("grid_time_modal_status"),
        footer = tagList(
          actionButton("n_cols_confirm_proceed", "Proceed with current values", class = "btn-primary")
        ),
        easyClose = FALSE
      ))
    }
  }, priority = 999)

  # Live status line inside the modal: recomputes on every edit and reports
  # whether the current (edited) combination is now under the threshold.
  output$grid_time_modal_status <- renderUI({
    nk <- input$n_cols_modal_edit %||% input$n_cols
    nr <- input$n_rows_modal_edit %||% input$n_rows
    if (is.null(nk) || is.null(nr) || !is.finite(nk) || !is.finite(nr) || nk < 1 || nr < 1) return(NULL)
    est <- (nk ^ 2) * nr
    ok  <- est <= grid_time_threshold
    div(style = paste0("margin-top:10px; font-size:12px; color:", if (ok) "#14532d" else "#78350f", ";"),
        paste0("predictions² × scenarios = ", nk, "² × ", nr, " = ", format(est, big.mark = ","),
               " — threshold is ", format(grid_time_threshold, big.mark = ","), ". ",
               if (ok) "This is now within a comfortable range; closing…" else "Still above the threshold."),
        div(style = "margin-top:6px; font-size:11px; color:#374151;",
            "k² because each additional prediction slows things down more than the previous one — not by a fixed amount, but by an increasing one (details: k−1 sequential FFT convolutions, each over a wider distribution than the last)."))
  })

  # As soon as the edited values fall at/under the threshold, apply them to
  # the real inputs and close the modal automatically — no button needed.
  observeEvent(list(input$n_cols_modal_edit, input$n_rows_modal_edit), {
    nk <- input$n_cols_modal_edit
    nr <- input$n_rows_modal_edit
    if (is.null(nk) || is.null(nr) || !is.finite(nk) || !is.finite(nr) || nk < 1 || nr < 1) return()
    est <- (nk ^ 2) * nr
    if (est <= grid_time_threshold) {
      last_confirmed_est(est)
      confirmed_n_cols(as.integer(nk))
      confirmed_n_rows(as.integer(nr))
      render_blocked(FALSE)
      unblock_trigger(isolate(unblock_trigger()) + 1L)
      updateNumericInput(session, "n_cols", value = nk)
      updateNumericInput(session, "n_rows", value = nr)
      removeModal()
    }
  }, ignoreInit = TRUE)

  observeEvent(input$n_cols_confirm_proceed, {
    nk <- isolate(input$n_cols_modal_edit) %||% isolate(input$n_cols)
    nr <- isolate(input$n_rows_modal_edit) %||% isolate(input$n_rows)
    last_confirmed_est((nk ^ 2) * nr)
    confirmed_n_cols(as.integer(nk))
    confirmed_n_rows(as.integer(nr))
    render_blocked(FALSE)
    unblock_trigger(isolate(unblock_trigger()) + 1L)
    updateNumericInput(session, "n_cols", value = nk)
    updateNumericInput(session, "n_rows", value = nr)
    removeModal()
  })

  observe({
    v <- input$n_rows
    if (is.null(v) || !is.finite(v)) return()  # empty field mid-typing: wait, don't clobber
    if (v < 1)                  { updateNumericInput(session, "n_rows", value = 1); session$sendCustomMessage("shake_input", list(id="n_rows")) }
    else if (v != round(v))     { updateNumericInput(session, "n_rows", value = max(1L, round(v))); session$sendCustomMessage("shake_input", list(id="n_rows")) }
  }, priority = 1000)

  observe({
    req(input$bf_threshold)
    if (!is.finite(input$bf_threshold) || input$bf_threshold <= 0) {
      updateNumericInput(session, "bf_threshold", value = 3)
      session$sendCustomMessage("shake_input", list(id="bf_threshold")) }
  })

  observeEvent(list(input$alpha, input$bf_threshold, input$use_bonferroni, input$conv_rule, input$h1_wiggle), {
    if (!is.null(input$n_rows) && !is.null(input$n_cols)) invalidate_results()
  }, ignoreInit = TRUE)

  # Switching the conventional test rule: disjunction needs a familywise correction, so Bonferroni is
  # ticked automatically (and unticked again for the conjunction). Skipped while a session is restored.
  skip_rule_tick <- reactiveVal(FALSE)
  rule_tick_pending <- reactiveVal(FALSE)   # TRUE while the automatic tick is on its way to the server
  observeEvent(input$conv_rule, {
    if (isolate(skip_rule_tick())) { skip_rule_tick(FALSE); return() }
    want <- identical(input$conv_rule, "any")
    rule_tick_pending(!identical(isTRUE(input$use_bonferroni), want))
    updateCheckboxInput(session, "use_bonferroni", value = want)
  }, ignoreInit = TRUE)
  observeEvent(input$use_bonferroni, rule_tick_pending(FALSE), ignoreInit = TRUE)

  
  observeEvent(list(input$set_all_p_ctrl, input$set_all_p_exp), {
    req(is.finite(input$n_cols) && input$n_cols >= 1)
    req(is.finite(input$set_all_p_ctrl), is.finite(input$set_all_p_exp))
    init_column_defaults()
    for (c in seq_len(max(1L, as.integer(safe_num(input$n_cols, 1L))))) {
      stored[[paste0("col_", c, "_p_ctrl")]] <- input$set_all_p_ctrl
      stored[[paste0("col_", c, "_p_exp")]]  <- input$set_all_p_exp
    }
    invalidate_results()
    results_display_version(isolate(results_display_version()) + 1L)
  }, ignoreInit = TRUE)

  observeEvent(list(input$set_all_h1_relation, input$set_all_h1_ref), {
    req(input$n_cols)
    init_column_defaults()
    n_pred  <- safe_num(isolate(input$n_cols), 3L)
    rel_val <- input$set_all_h1_relation
    ref_val <- clamp11(safe_num(input$set_all_h1_ref, 0))
    for (c in seq_len(n_pred)) {
      stored[[paste0("col_", c, "_h1_relation")]] <- rel_val
      stored[[paste0("col_", c, "_h1_ref")]]      <- ref_val
    }
    invalidate_results()
    results_display_version(isolate(results_display_version()) + 1L)
  }, ignoreInit = TRUE)
  
  # Per-row N-input watchers: each depends only on its own N_r input.
  # ignoreInit left at default FALSE because the N inputs are rendered by
  # card_grid after these handlers are created (NULL -> first value), and the
  # all.equal() guard against `stored` absorbs the harmless initial value.
  observe({
    n_rows_in <- suppressWarnings(as.integer(n_rows_d() %||% NA_integer_))
    req(isTRUE(is.finite(n_rows_in)) && n_rows_in >= 1)
    for (r in seq_len(n_rows_in)) {
      key <- paste0("n_sync_", r)
      if (is.null(n_sync_created[[key]])) {
        n_sync_created[[key]] <- TRUE

        local({
          n_id      <- paste0("N_", r)
          n_d       <- debounce(reactive(input[[n_id]]), 400)
          observeEvent(n_d(), {
            if (isolate(sync_lock())) return()
            current_n <- n_d()
            if (!is.null(current_n) && is.finite(current_n) && current_n >= 1 &&
                !isTRUE(all.equal(current_n, stored[[n_id]]))) {
              stored[[n_id]] <- current_n
              invalidate_results()
            }
          }, ignoreNULL = FALSE)
        })
      }
    }
  })

  # Per-cell watchers: each cell installs six lightweight observeEvents that
  # depend only on that cell's own inputs, replacing the old O(rows*cols)
  # full-grid rescan that fired on every keystroke anywhere.
  observe({
    n_rows_in <- suppressWarnings(as.integer(n_rows_d() %||% NA_integer_))
    n_cols_in <- suppressWarnings(as.integer(n_cols_d() %||% NA_integer_))
    req(isTRUE(is.finite(n_rows_in)) && n_rows_in >= 1,
        isTRUE(is.finite(n_cols_in)) && n_cols_in >= 1)
    if (isolate(render_blocked())) return()
    for (r in seq_len(n_rows_in)) {
      for (c in seq_len(n_cols_in)) {
        key <- paste0("cell_sync_", r, "_", c)
        if (is.null(cell_sync_created[[key]])) {
          cell_sync_created[[key]] <- TRUE

          local({
            cc <- c
            prefix <- paste0("cell_", r, "_", cc)

            observeEvent(input[[paste0(prefix, "_h1_relation")]], {
              if (isolate(sync_lock())) return()
              cur <- input[[paste0(prefix, "_h1_relation")]]
              if (!is.null(cur) && !identical(cur, stored[[paste0("col_", cc, "_h1_relation")]])) {
                sync_lock(TRUE)
                stored[[paste0("col_", cc, "_h1_relation")]] <- cur
                sync_column_inputs(cc, skip_prefix = prefix)
                sync_lock(FALSE)
                invalidate_results()
                session$sendCustomMessage("restore_scroll_rows", list())
              }
            })

            observeEvent(input[[paste0(prefix, "_h1_ref")]], {
              if (isolate(sync_lock())) return()
              cur <- input[[paste0(prefix, "_h1_ref")]]
              if (!is.null(cur) && is.finite(cur) && !isTRUE(all.equal(cur, stored[[paste0("col_", cc, "_h1_ref")]]))) {
                sync_lock(TRUE)
                clamped <- clamp11(cur)
                stored[[paste0("col_", cc, "_h1_ref")]] <- clamped
                sync_column_inputs(cc, skip_prefix = prefix)
                if (!isTRUE(all.equal(cur, clamped)))
                  updateNumericInput(session, paste0(prefix, "_h1_ref"), value = clamped)
                sync_lock(FALSE)
                invalidate_results()
                session$sendCustomMessage("restore_scroll_rows", list())
              }
            })

            observeEvent(input[[paste0(prefix, "_p_ctrl")]], {
              if (isolate(sync_lock())) return()
              cur <- input[[paste0(prefix, "_p_ctrl")]]
              if (!is.null(cur) && is.finite(cur) && !isTRUE(all.equal(cur, stored[[paste0("col_", cc, "_p_ctrl")]]))) {
                sync_lock(TRUE)
                clamped <- clamp01(cur)
                stored[[paste0("col_", cc, "_p_ctrl")]] <- clamped
                sync_column_inputs(cc, skip_prefix = prefix)
                if (!isTRUE(all.equal(cur, clamped)))
                  updateNumericInput(session, paste0(prefix, "_p_ctrl"), value = clamped)
                sync_lock(FALSE)
                invalidate_results()
                session$sendCustomMessage("restore_scroll_rows", list())
              }
            })

            observeEvent(input[[paste0(prefix, "_p_exp")]], {
              if (isolate(sync_lock())) return()
              cur <- input[[paste0(prefix, "_p_exp")]]
              if (!is.null(cur) && is.finite(cur) && !isTRUE(all.equal(cur, stored[[paste0("col_", cc, "_p_exp")]]))) {
                sync_lock(TRUE)
                clamped <- clamp01(cur)
                stored[[paste0("col_", cc, "_p_exp")]] <- clamped
                sync_column_inputs(cc, skip_prefix = prefix)
                if (!isTRUE(all.equal(cur, clamped)))
                  updateNumericInput(session, paste0(prefix, "_p_exp"), value = clamped)
                sync_lock(FALSE)
                invalidate_results()
                session$sendCustomMessage("restore_scroll_rows", list())
              }
            })
          })
        }
      }
    }
  })
  
  observeEvent(input$simulate_data, {
    req(!isolate(compute_pending()))
    missing_fields <- c(
      if (!is.finite(input$n_cols)) "Number of predictions",
      if (!is.finite(input$n_rows)) "Number of scenarios"
    )
    if (length(missing_fields) > 0) {
      showModal(modalDialog(
        title = "Missing input",
        paste0(paste(missing_fields, collapse = " and "), " must be filled in before computing."),
        footer = tagList(modalButton("OK")),
        easyClose = TRUE
      ))
      req(FALSE)
    }
    if (isolate(rule_tick_pending())) {
      shinyjs::delay(600, shinyjs::click("simulate_data"))
      req(FALSE)
    }
    # The grid size (k, scenarios) and the per-scenario N are watched with a 400 ms debounce. A click right
    # after typing must not race with that: wait until the grid has caught up, and copy the current N values
    # now, so that the late debounce neither computes with an old N nor invalidates the fresh results.
    if (!isTRUE(as.integer(n_cols_d()) == as.integer(input$n_cols)) ||
        !isTRUE(as.integer(n_rows_d()) == as.integer(input$n_rows))) {
      shinyjs::delay(600, shinyjs::click("simulate_data"))
      req(FALSE)
    }
    for (r_n in seq_len(as.integer(input$n_rows))) {
      v_n <- input[[paste0("N_", r_n)]]
      if (!is.null(v_n) && is.finite(v_n) && v_n >= 1) stored[[paste0("N_", r_n)]] <- v_n
    }
    init_column_defaults()
    # Warn if true θ_t − θ_c is on the wrong side of the H<sub>A</sub> boundary
    # Warn if any prediction has a near-zero effect size
    small_effect <- vapply(seq_len(max(1L, as.integer(safe_num(input$n_cols, 1L)))), function(c) {
      p_ctrl <- stored[[paste0("col_", c, "_p_ctrl")]]
      p_exp  <- stored[[paste0("col_", c, "_p_exp")]]
      if (is.null(p_ctrl) || is.null(p_exp)) return(FALSE)
      abs(p_ctrl - p_exp) < 0.01
    }, logical(1))
    if (any(small_effect)) {
      showNotification(
        div(
          tags$strong("Small effect size detected"),
          tags$br(),
          paste0("Prediction", if (sum(small_effect) > 1) "s" else "", " ",
                 paste(which(small_effect), collapse = ", "),
                 ": |p(ctrl) − p(exp)| < 0.01. BF results may be unreliable.")
        ),
        type = "warning", duration = 10
      )
    }
    n_rows_now <- input$n_rows
    n_cols_now <- input$n_cols
    use_par_now <- isTRUE(input$use_parallel)
    n_cores_now <- if (use_par_now) max(1L, min(parallel::detectCores(logical = FALSE) - 1L, n_rows_now)) else 1L
    sub_text <- paste0(
      n_rows_now, " scenario(s), ", n_cols_now, " prediction(s)",
      if (use_par_now && n_cores_now > 1) paste0(" - ", n_cores_now, " cores") else ""
    )
    if (use_par_now && n_cores_now > 1) {
      session$sendCustomMessage("show_computing_overlay",
        list(title = "Computing power...", sub = sub_text, step = "Running in parallel..."))
    } else {
      session$sendCustomMessage("show_computing_overlay",
        list(title = "Computing power...", sub = sub_text, progress = 0, step = ""))
    }
    compute_pending(TRUE)
  }, ignoreInit = TRUE)

  observeEvent(compute_pending(), {
    req(compute_pending())
    req(is.finite(input$alpha),        input$alpha > 0)
    req(is.finite(input$bf_threshold), input$bf_threshold > 0)
    req(is.finite(input$h1_wiggle),    input$h1_wiggle > 0)
    req(is.finite(input$n_cols), input$n_cols >= 1)
    req(is.finite(input$n_rows), input$n_rows >= 1)
    compute_pending(FALSE)
    init_column_defaults()
    n_rows <- input$n_rows

    use_par <- isTRUE(input$use_parallel)
    n_cores <- if (use_par) max(1L, min(parallel::detectCores(logical = FALSE) - 1L, n_rows)) else 1L
    all_params <- lapply(seq_len(n_rows), extract_row_params)

    if (use_par && n_cores > 1) {
      results <- par_lapply(all_params, compute_row_from_params, n_cores, .worker_fns)
      results <- lapply(results, function(r) if (inherits(r, "try-error") || is.null(r)) NULL else r)
      # Retry any failed rows serially — handles OS-killed workers (heavy
      # convolution grids with small bin size can exhaust memory in forks).
      failed <- which(vapply(results, is.null, logical(1)))
      if (length(failed) > 0) {
        for (r in failed) {
          results[[r]] <- tryCatch(compute_row_from_params(all_params[[r]]), error = function(e) NULL)
        }
      }
      for (r in seq_len(n_rows)) row_sim_results[[paste0("row_sim_", r)]] <- results[[r]]
      has_results(TRUE)
      results_valid(TRUE)
      session$sendCustomMessage("restore_scroll_rows", list())
      session$sendCustomMessage("show_computing_overlay",
        list(title = "Rendering results...", sub = ""))
      results_display_version(isolate(results_display_version()) + 1L)
    } else {
      compute_queue(list(params = all_params, n = n_rows, done = 0L))
      compute_row_rv(1L)
    }
  }, ignoreInit = TRUE)

  observeEvent(compute_row_rv(), {
    rv <- isolate(compute_row_rv())
    if (rv < 1L) return()
    q  <- isolate(compute_queue())
    if (is.null(q)) return()

    r     <- rv
    total <- q$n
    res   <- tryCatch(compute_row_from_params(q$params[[r]]), error = function(e) NULL)
    row_sim_results[[paste0("row_sim_", r)]] <- res

    pct  <- r / total
    step <- paste0("Scenario ", r, " / ", total)
    if (r < total) {
      session$sendCustomMessage("show_computing_overlay",
        list(title = "Computing power...", sub = "", progress = pct, step = step))
      compute_row_rv(r + 1L)
    } else {
      has_results(TRUE)
      results_valid(TRUE)
      session$sendCustomMessage("restore_scroll_rows", list())
      session$sendCustomMessage("show_computing_overlay",
        list(title = "Rendering results...", sub = ""))
      results_display_version(isolate(results_display_version()) + 1L)
      compute_queue(NULL)
      compute_row_rv(0L)
    }
  }, ignoreInit = TRUE)

  output$power_curve_plot <- renderPlotly({
    req(results_valid())
    req(selected_plot_row(), is.finite(input$n_cols) && input$n_cols >= 1)
    r <- selected_plot_row()
    row_obj <- get_row_sim(paste0("row_sim_", r))
    req(row_obj)
    
    x <- seq_len(max(1L, as.integer(safe_num(input$n_cols, 1L))))
    pa_bf_type_val <- input$pa_bf_type %||% "ha_vs_ubm"
    use_ratio_pa   <- identical(pa_bf_type_val, "ha_vs_h0")
    bf_props <- vapply(seq_len(max(1L, as.integer(safe_num(input$n_cols, 1L)))), function(c) {
      s <- row_obj$summaries[[c]]
      if (use_ratio_pa) s$prop_above_threshold_ratio else s$prop_above_threshold
    }, numeric(1))
    bf_name <- paste0(bf_metric_name(length(x)), " (τ = ", fmt(input$bf_threshold), ")")

    plot_ly() |>
      add_trace(
        x = x,
        y = row_obj$power_values,
        type = "scatter",
        mode = "lines+markers",
        name = freq_metric_name(length(x)),
        line = list(width = 3, color = "#0b5c55", shape = "spline", smoothing = 0.6),
        marker = list(size = 9, color = "#0b5c55", line = list(width = 2, color = "#ffffff")),
        hovertemplate = "Predictions 1 to %{x}<br>Conventional power: %{y:.4f}<extra></extra>"
      ) |>
      add_trace(
        x = x,
        y = bf_props,
        type = "scatter",
        mode = "lines+markers",
        name = bf_name,
        line = list(width = 3, color = "#334155", dash = "dot", shape = "spline", smoothing = 0.6),
        marker = list(size = 9, color = "#334155", symbol = "diamond", line = list(width = 2, color = "#ffffff")),
        hovertemplate = paste0("Predictions 1 to %{x}<br>", bf_name, ": %{y:.4f}<extra></extra>")
      ) |>
      add_trace(
        x = c(NA), y = c(NA),
        type = "scatter", mode = "lines",
        name = "Reference (0.5)",
        line = list(color = "#e3e9f2", dash = "dot", width = 1),
        showlegend = TRUE, hoverinfo = "skip"
      ) |>
      layout(
        font = list(family = "Inter, Segoe UI, system-ui, sans-serif", color = "#1f2937"),
        title = list(
          text = paste0("N = ", row_obj$n_value, " per group per prediction"),
          x = 0.02, xanchor = "left", y = 0.97,
          font = list(size = 15, color = "#334155")
        ),
        paper_bgcolor = "#ffffff",
        plot_bgcolor = "#ffffff",
        legend = list(
          orientation = "h", x = 0.5, xanchor = "center", y = -0.18, yanchor = "top",
          bgcolor = "rgba(255,255,255,0)", font = list(size = 12.5)
        ),
        margin = list(l = 64, r = 28, b = 90, t = 50),
        xaxis = list(
          title = list(text = "Joint across predictions 1 to k", font = list(size = 13, color = "#334155")),
          showgrid = FALSE,
          zeroline = FALSE,
          showline = TRUE, linecolor = "#d8e2ef", linewidth = 1,
          ticks = "outside", tickcolor = "#d8e2ef", ticklen = 5,
          tickfont = list(size = 12, color = "#334155"),
          tickmode = "linear",
          dtick = k_tick_step(input$n_cols)
        ),
        yaxis = list(
          title = list(text = prob_axis_name(length(x)), font = list(size = 13, color = "#334155")),
          range = c(0, 1.02),
          gridcolor = "#eef2f8",
          zeroline = FALSE,
          tickfont = list(size = 12, color = "#334155")
        ),
        shapes = lapply(c(0.2, 0.5, 0.8), function(yv) {
          list(type = "line", x0 = min(x), x1 = max(x), y0 = yv, y1 = yv,
               line = list(color = "#e3e9f2", dash = "dot", width = 1), layer = "below")
        })
      ) |>
      config(displayModeBar = TRUE, displaylogo = FALSE, responsive = TRUE)
  })
  
  
  observe({
    req(n_rows_d())
    req(is.finite(n_rows_d()) && n_rows_d() >= 1)
    for (r in seq_len(max(1L, as.integer(safe_num(n_rows_d(), 1L))))) {
      key <- paste0("plot_handler_", r)
      if (is.null(handlers_created[[key]])) {
        handlers_created[[key]] <- TRUE
        
        local({
          rr <- r
          observeEvent(input[[paste0("show_plot_", rr)]], {
            req(results_valid())
            selected_plot_row(rr)
            showModal(
              modalDialog(
                title = NULL,
                plotlyOutput("power_curve_plot", height = "440px"),
                disjunction_note(),
                footer = div(
                  style = "display:flex; justify-content:space-between; align-items:center;",
                  downloadButton("dl_power_curve", "Save plot",
                                 style = "background:#0b5c55; color:#fff; border:none;"),
                  modalButton("Dismiss")
                ),
                size = "l",
                easyClose = TRUE
              )
            )
          }, ignoreInit = TRUE)
        })
      }
    }
  })
  
  observe({
    req(n_rows_d(), n_cols_d())
    if (isolate(render_blocked())) return()
    for (r in seq_len(max(1L, as.integer(safe_num(n_rows_d(), 1L))))) {
      for (c in seq_len(max(1L, as.integer(safe_num(n_cols_d(), 1L))))) {
        key <- paste0("show_hist_handler_", r, "_", c)
        if (is.null(show_hist_handlers_created[[key]])) {
          show_hist_handlers_created[[key]] <- TRUE
          
          local({
            rr <- r
            cc <- c
            
            observeEvent(input[[paste0("cell_", rr, "_", cc, "_show_hist")]], {
              req(results_valid())
              row_obj <- get_row_sim(paste0("row_sim_", rr))
              req(row_obj)
              
              log_h0 <- row_obj$log_bf_h0_cum[, cc]
              log_ha <- row_obj$log_bf_ha_cum[, cc]
              log_ratio <- row_obj$log_bf_ratio_cum[, cc]
              
              log_h0 <- log_h0[is.finite(log_h0)] / log(10)
              log_ha <- log_ha[is.finite(log_ha)] / log(10)
              log_ratio <- log_ratio[is.finite(log_ratio)] / log(10)
              
              req(length(log_h0) > 0 || length(log_ha) > 0 || length(log_ratio) > 0)
              
              log_thr <- log10(input$bf_threshold)
              xmax <- max(c(log_h0, log_ha, log_ratio, log_thr), na.rm = TRUE)
              
              bf_prefix <- if (cc > 1) "j" else ""
              modal_title <- paste0("Scenario ", rr, " — ",
                                    if (cc == 1) paste("Prediction", cc)
                                    else paste0("Joint across predictions 1–", cc))

              # Exact percentages from the analytic distribution
              s_exact   <- row_obj$summaries[[cc]]
              exact_ha_ubm <- s_exact$prop_above_threshold
              exact_ha_h0  <- s_exact$prop_above_threshold_ratio

              # Store for PDF download
              hist_data$log_h0          <- log_h0
              hist_data$log_ha          <- log_ha
              hist_data$log_ratio       <- log_ratio
              hist_data$log_thr         <- log_thr
              hist_data$bf_prefix       <- bf_prefix
              hist_data$modal_title     <- modal_title
              hist_data$exact_ha_ubm    <- exact_ha_ubm
              hist_data$exact_ha_h0     <- exact_ha_h0
              hist_data$med_log10_h0    <- log10(s_exact$median_bf_h0)
              hist_data$med_log10_ha    <- log10(s_exact$median_bf_ha)
              hist_data$med_log10_ratio <- log10(s_exact$median_bf_ratio)

              plot_id <- paste0("bf_raincloud_", rr, "_", cc)

              output[[plot_id]] <- renderPlot({
                j <- bf_prefix
                p1 <- make_gg_violin(log_h0,    paste0("BF(", j, "H<sub>0</sub> vs UBM)"),
                                     "#cbd5e1", "#334155", log_thr,
                                     exact_median_log10 = log10(s_exact$median_bf_h0))
                p2 <- make_gg_violin(log_ha,    paste0("BF(", j, "H<sub>A</sub> vs UBM)"),
                                     "#ccfbf1", "#0b5c55", log_thr,
                                     exact_pct_above = exact_ha_ubm,
                                     exact_median_log10 = log10(s_exact$median_bf_ha))
                p3 <- make_gg_violin(log_ratio, paste0("BF(", j, "H<sub>A</sub> vs ", j, "H<sub>0</sub>)"),
                                     "#fef3c7", "#78350f", log_thr,
                                     exact_pct_above = exact_ha_h0,
                                     exact_median_log10 = log10(s_exact$median_bf_ratio))
                patchwork::wrap_plots(p1, p2, p3, nrow = 3, ncol = 1)
              }, res = 110)

              showModal(
                modalDialog(
                  title = modal_title,
                  plotOutput(plot_id, height = "720px"),
                  div(style = "margin-top:6px; font-size:12px; color:#334155;",
                      "Curve: distribution of the Bayes factor across simulated data sets (2000 draws). Box: quartiles with the median line. The printed median and the percentages are exact."),
                  footer = div(
                    style = "display:flex; justify-content:space-between; align-items:center;",
                    downloadButton("dl_bf_boxplot", "Save plot",
                                   style = "background:#0b5c55; color:#fff; border:none;"),
                    modalButton("Dismiss")
                  ),
                  size = "l",
                  easyClose = TRUE
                )
              )
              
              
              
            }, ignoreInit = TRUE)
          })
        }
      }
    }
  })
  
  # ---- Outcome table observers (one per cell, registered lazily) -------------
  observe({
    req(n_rows_d(), n_cols_d())
    req(is.finite(n_rows_d()) && n_rows_d() >= 1,
        is.finite(n_cols_d()) && n_cols_d() >= 1)
    if (isolate(render_blocked())) return()
    for (r in seq_len(max(1L, as.integer(safe_num(n_rows_d(), 1L))))) {
      for (c in seq_len(max(1L, as.integer(safe_num(n_cols_d(), 1L))))) {
        key <- paste0("show_atoms_handler_", r, "_", c)
        if (is.null(show_atoms_handlers_created[[key]])) {
          show_atoms_handlers_created[[key]] <- TRUE

          local({
            rr <- r
            cc <- c

            observeEvent(input[[paste0("cell_", rr, "_", cc, "_show_atoms")]], {
              req(results_valid())
              row_obj <- get_row_sim(paste0("row_sim_", rr))
              req(row_obj)
              a <- row_obj$atoms[[cc]]
              req(a)

              # Expand (kc, ke) grid from the atom vectors
              n_kc <- length(a$kc)
              n_ke <- length(a$ke)
              kc_grid <- rep(a$kc, times = n_ke)
              ke_grid <- rep(a$ke, each  = n_kc)

              df <- data.frame(
                `Successes (control)`   = kc_grid,
                `Successes (treatment)` = ke_grid,
                `P(outcome)`    = a$w,
                `BF(H₀ vs UBM)` = a$bf_h0,
                `BF(H<sub>A</sub> vs UBM)` = a$bf_ha,
                `BF(H<sub>A</sub> vs H<sub>0</sub>)`  = a$bf_ratio,
                check.names = FALSE,
                stringsAsFactors = FALSE
              )

              # Sort by descending probability
              df <- df[order(-df[["P(outcome)"]]), ]

              # Total probability mass covered by these outcome pairs
              w_tot   <- sum(a$w)
              n_total <- (row_obj$n_value + 1L)^2
              n_kept  <- nrow(df)
              pairs_excluded <- n_kept < n_total

              # Weighted-median summary row
              wt_med <- function(v, w) {
                ok  <- !is.na(v) & !is.na(w)
                v   <- v[ok]; w <- w[ok]
                ord <- order(v)
                v[ord][which(cumsum(w[ord]) / sum(w) >= 0.5)[1]]
              }
              summary_row <- data.frame(
                `Successes (control)`   = "Median BF",
                `Successes (treatment)` = "",
                `P(outcome)`    = NA_real_,
                `BF(H₀ vs UBM)` = wt_med(a$bf_h0,    a$w),
                `BF(H<sub>A</sub> vs UBM)` = wt_med(a$bf_ha,    a$w),
                `BF(H<sub>A</sub> vs H<sub>0</sub>)`  = wt_med(a$bf_ratio, a$w),
                check.names = FALSE,
                stringsAsFactors = FALSE
              )
              df[["Successes (control)"]]   <- as.character(df[["Successes (control)"]])
              df[["Successes (treatment)"]] <- as.character(df[["Successes (treatment)"]])
              df_show <- rbind(df, summary_row)

              dt_id <- paste0("atoms_dt_", rr, "_", cc)
              output[[dt_id]] <- DT::renderDT({
                DT::datatable(
                  df_show,
                  rownames = FALSE,
                  escape = FALSE,
                  options = list(
                    pageLength = 25,
                    scrollX = TRUE,
                    dom = "ltipr",
                    order = list(),       # preserve our sort order
                    rowCallback = DT::JS(
                      "function(row, data, index) {",
                      "  if (index === this.api().data().length - 1) {",
                      "    $(row).attr('title', 'Median BF across all retained outcome pairs, weighted by outcome probability under θ_A');",
                      "  }",
                      "}"
                    ),
                    drawCallback = DT::JS(paste0(
                      "function() {",
                      "  var info = this.api().page.info();",
                      "  var el = document.getElementById('note_", dt_id, "');",
                      "  if (el) el.style.display = (info.page === info.pages - 1) ? 'block' : 'none';",
                      "}"
                    ))
                  ),
                  class = "compact stripe hover",
                  selection = "none"
                ) |>
                  DT::formatRound("P(outcome)",    digits = 10) |>
                  DT::formatRound("BF(H₀ vs UBM)", digits = 3)  |>
                  DT::formatRound("BF(H<sub>A</sub> vs UBM)", digits = 3)  |>
                  DT::formatRound("BF(H<sub>A</sub> vs H<sub>0</sub>)",  digits = 3)  |>
                  DT::formatStyle(columns = colnames(df_show), fontSize = "13px") |>
                  DT::formatStyle(
                    "Successes (control)",
                    target = "row",
                    fontWeight = DT::styleEqual("Median BF", "bold")
                  )
              })

              showModal(
                modalDialog(
                  title = paste("Scenario", rr, "— Prediction", cc, ": outcome probability table"),
                  tags$div(
                    style = "margin-bottom:10px; padding:8px 12px; background:#f0fdf4; border:1px solid #bbf7d0; border-radius:6px; font-size:13px; color:#14532d;",
                    HTML(
                      if (pairs_excluded) paste0(
                        "<strong>", n_kept, " of ", n_total, " outcome pairs used.</strong>",
                        " Each pair is one (control successes, treatment successes) combination.",
                        " For each group separately, outcomes in the far tail — more than 10<sup>", abs(as.integer(input$w_tol_exp)), "</sup> times",
                        " less probable than that group's most likely outcome — were dropped.",
                        " This threshold is relative so it stays well-calibrated across all sample sizes.",
                        " <strong>Probability mass retained: &gt;99.9999%.</strong>"
                      ) else paste0(
                        "<strong>All ", n_total, " outcome pairs used.</strong>",
                        " Each pair is one (control successes, treatment successes) combination.",
                        " No outcomes were excluded.",
                        " <strong>Probability mass retained: 100%.</strong>"
                      )
                    )
                  ),
                  DT::DTOutput(dt_id),
                  tags$div(
                    id = paste0("note_", dt_id),
                    style = "display:none; margin-top:12px; padding:8px 12px; background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px; font-size:12px; color:#374151;",
                    HTML("<strong>Median BF</strong>: the median Bayes factor you would expect to observe if the true parameters are θ<sub>t</sub> and θ<sub>c</sub>. Each possible outcome pair (control count, treatment count) occurs with probability P(outcome) under the assumed true values; the median BF is the BF at which the cumulative probability first reaches 50%. In other words, there is a 50% chance of observing a BF <em>below</em> this value and a 50% chance of observing a BF <em>above</em> it.")
                  ),
                  footer = modalButton("Close"),
                  size = "xl",
                  easyClose = TRUE
                )
              )
            }, ignoreInit = TRUE)
          })
        }
      }
    }
  })

  observeEvent(input$show_all_plots, {
    req(results_valid(), input$n_rows, input$n_cols)
    req(is.finite(input$n_rows) && input$n_rows >= 1,
        is.finite(input$n_cols) && input$n_cols >= 1)
    n_cols <- input$n_cols
    thr_val        <- fmt(input$bf_threshold)
    use_ratio_pa   <- identical(input$pa_bf_type %||% "ha_vs_ubm", "ha_vs_h0")
    bf_joint_tag   <- if (use_ratio_pa) {
      if (n_cols > 1) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)"
    } else {
      if (n_cols > 1) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)"
    }
    bf_trace_label <- paste0("Probability of ", bf_joint_tag, " > ", thr_val)
    bf_hover_label <- paste0("Probability of ", bf_joint_tag, " > ", thr_val)

    palette <- c("#0b5c55", "#334155", "#78350f", "#7c3aed", "#be123c",
                 "#0e7490", "#4d7c0f", "#a21caf", "#1d4ed8", "#9f1239")
    p <- plot_ly()
    for (r in seq_len(max(1L, as.integer(safe_num(input$n_rows, 1L))))) {
      row_obj <- get_row_sim(paste0("row_sim_", r))
      if (is.null(row_obj)) next
      col_r <- palette[((r - 1) %% length(palette)) + 1]
      x <- seq_len(max(1L, as.integer(safe_num(input$n_cols, 1L))))
      bf_props <- vapply(seq_len(max(1L, as.integer(safe_num(input$n_cols, 1L)))), function(c) {
        s <- row_obj$summaries[[c]]
        if (use_ratio_pa) s$prop_above_threshold_ratio else s$prop_above_threshold
      }, numeric(1))
      p <- p |>
        add_trace(
          x = x, y = row_obj$power_values,
          type = "scatter", mode = "lines+markers",
          name = freq_metric_name(n_cols),
          legendgroup = paste0("scenario_", r),
          legendgrouptitle = list(text = paste0("N = ", stored[[paste0("N_", r)]]), font = list(size = 11, color = "#374151")),
          line   = list(width = 2.8, color = col_r, shape = "spline", smoothing = 0.6),
          marker = list(size = 7, color = col_r, line = list(width = 1.5, color = "#ffffff")),
          hovertemplate = paste0("Scenario ", r, "<br>Predictions 1 to %{x}<br>", prob_axis_name(n_cols), ": %{y:.4f}<extra></extra>")
        ) |>
        add_trace(
          x = x, y = bf_props,
          type = "scatter", mode = "lines+markers",
          name = bf_legend_name(n_cols),
          legendgroup = paste0("scenario_", r),
          line   = list(width = 2.2, color = col_r, dash = "dot", shape = "spline", smoothing = 0.6),
          marker = list(size = 6, color = col_r, symbol = "diamond", line = list(width = 1.5, color = "#ffffff")),
          hovertemplate = paste0("Scenario ", r, "<br>Predictions 1 to %{x}<br>",
                                 bf_hover_label, ": %{y:.4f}<extra></extra>")
        )
    }
    p <- p |>
      layout(
        font = list(family = "Inter, Segoe UI, system-ui, sans-serif", color = "#1f2937"),
        paper_bgcolor = "#ffffff", plot_bgcolor = "#ffffff",
        legend = list(orientation = "v", x = 1.02, xanchor = "left", y = 1, yanchor = "top",
                      bgcolor = "rgba(248,250,253,0.9)", bordercolor = "#e3eaf3", borderwidth = 1,
                      font = list(size = 10.5), tracegroupgap = 4,
                      title = list(text = paste0("Sample size per group per prediction<br>(BF evidence threshold τ = ", thr_val, ")"), font = list(size = 10.5))),
        margin = list(l = 64, r = 200, b = 58, t = 28),
        xaxis = list(
          title = list(text = "Joint across predictions 1 to k", font = list(size = 13, color = "#334155")),
          showgrid = FALSE, zeroline = FALSE,
          showline = TRUE, linecolor = "#d8e2ef", linewidth = 1,
          ticks = "outside", tickcolor = "#d8e2ef", ticklen = 5,
          tickfont = list(size = 12, color = "#334155"), tickmode = "linear", dtick = k_tick_step(n_cols),
          range = list(0.5, input$n_cols + 0.5)
        ),
        yaxis = list(
          title = list(text = prob_axis_name(n_cols), font = list(size = 13, color = "#334155")),
          range = c(0, 1.02), gridcolor = "#eef2f8", zeroline = FALSE,
          tickfont = list(size = 12, color = "#334155")
        ),
        shapes = lapply(c(0.2, 0.5, 0.8), function(yv)
          list(type = "line", x0 = 1, x1 = input$n_cols, y0 = yv, y1 = yv,
               line = list(color = "#e3e9f2", dash = "dot", width = 1), layer = "below"))
      ) |>
      config(displayModeBar = TRUE, displaylogo = FALSE, responsive = TRUE)

    all_plots_rv(p)
    showModal(modalDialog(
      title = NULL,
      plotlyOutput("all_power_curves_plot", height = "520px"),
      disjunction_note(),
      footer = div(
        style = "display:flex; justify-content:space-between; align-items:center;",
        downloadButton("dl_all_curves", "Save plot",
                       style = "background:#0b5c55; color:#fff; border:none;"),
        modalButton("Dismiss")
      ),
      size = "l", easyClose = TRUE
    ))
  }, ignoreInit = TRUE)

  # ---- Heatmap ---------------------------------------------------------------
  # Helper to build a heatmap plotly from stored matrices
  build_heatmap_plot <- function(z_mat, metric_label, colorbar_title, thr, n_vals, n_cols_val) {
    z_vals <- z_mat[!is.na(z_mat)]
    z_lo   <- if (length(z_vals) > 0) max(0, floor(min(z_vals) * 20) / 20) else 0
    col_scale <- list(
      list(0,    "rgb(220,38,38)"),
      list(0.25, "rgb(249,115,22)"),
      list(0.5,  "rgb(250,204,21)"),
      list(0.75, "rgb(134,239,172)"),
      list(1,    "rgb(21,128,61)")
    )
    plot_ly(
      x = seq_len(n_cols_val), y = n_vals, z = z_mat,
      type = "heatmap",
      colorscale = col_scale,
      zmin = z_lo, zmax = 1,
      hovertemplate = paste0("<b>%{y} — predictions 1 to %{x}</b><br>", metric_label, ": %{z:.4f}<extra></extra>"),
      colorbar = list(title = list(text = colorbar_title, side = "right"), tickformat = ".0%")
    ) |>
      layout(
        font  = list(family = "Inter, system-ui, sans-serif", color = "#1f2937"),
        xaxis = list(title = "Joint across predictions 1 to k", tickangle = 0, dtick = k_tick_step(n_cols_val)),
        yaxis = list(title = "Sample size per group per prediction"),
        paper_bgcolor = "#ffffff", plot_bgcolor = "#ffffff",
        margin = list(l = 70, r = 20, t = 40, b = 60)
      ) |>
      config(displayModeBar = FALSE, responsive = TRUE)
  }

  observeEvent(input$show_heatmap, {
    req(results_valid(), input$n_rows, input$n_cols)
    n_rows <- input$n_rows
    n_cols <- input$n_cols
    thr    <- input$bf_threshold

    z_ha   <- matrix(NA_real_, nrow = n_rows, ncol = n_cols)
    z_h0   <- matrix(NA_real_, nrow = n_rows, ncol = n_cols)
    z_freq <- matrix(NA_real_, nrow = n_rows, ncol = n_cols)
    n_vals <- character(n_rows)

    for (r in seq_len(n_rows)) {
      row_obj <- get_row_sim(paste0("row_sim_", r))
      n_vals[r] <- paste0("N=", if (!is.null(row_obj)) row_obj$n_value else "?", "")
      if (!is.null(row_obj)) {
        for (c in seq_len(n_cols)) {
          if (length(row_obj$summaries) >= c) {
            z_ha[r, c]   <- row_obj$summaries[[c]]$prop_above_threshold
            z_h0[r, c]   <- row_obj$summaries[[c]]$prop_above_threshold_ratio
          }
        }
        if (length(row_obj$power_values) >= n_cols)
          z_freq[r, ] <- row_obj$power_values[seq_len(n_cols)]
      }
    }

    # Sort rows by numeric N value so Y axis is always in ascending order
    n_numeric <- as.numeric(sub("N=", "", n_vals))
    ord <- order(n_numeric)
    z_ha   <- z_ha[ord, , drop = FALSE]
    z_h0   <- z_h0[ord, , drop = FALSE]
    z_freq <- z_freq[ord, , drop = FALSE]
    n_vals <- n_vals[ord]

    heatmap_data$z_ha      <- z_ha
    heatmap_data$z_h0      <- z_h0
    heatmap_data$z_freq    <- z_freq
    heatmap_data$n_vals    <- n_vals
    heatmap_data$n_cols_val <- n_cols
    heatmap_data$thr       <- thr

    joint  <- n_cols > 1
    ha_lbl <- if (joint) "jH<sub>A</sub>" else "H<sub>A</sub>"
    h0_lbl <- if (joint) "jH₀" else "H₀"

    p <- build_heatmap_plot(z_ha,
      metric_label   = paste0("Probability of BF(", ha_lbl, " vs UBM) > ", fmt(thr)),
      colorbar_title = paste0("Probability of BF(", ha_lbl, " vs UBM) > ", fmt(thr)),
      thr = thr, n_vals = n_vals, n_cols_val = n_cols)

    heatmap_rv(p)
    showModal(modalDialog(
      title = NULL,
      div(style = "margin-bottom:8px;",
        radioButtons("heatmap_metric", NULL,
          choiceNames  = list(
            tags$span(HTML(paste0("BF(", ha_lbl, " vs UBM)")), style = "font-size:13px;"),
            tags$span(HTML(paste0("BF(", ha_lbl, " vs ", h0_lbl, ")")), style = "font-size:13px;"),
            tags$span(freq_full_name(n_cols), style = "font-size:13px;")
          ),
          choiceValues = list("ha_ubm", "ha_h0", "freq"),
          selected = "ha_ubm", inline = TRUE
        )
      ),
      plotlyOutput("heatmap_plot", height = "420px"),
      footer = div(
        style = "display:flex; justify-content:space-between; align-items:center;",
        downloadButton("dl_heatmap", "Save plot",
                       style = "background:#0b5c55; color:#fff; border:none;"),
        modalButton("Dismiss")
      ),
      size = "l", easyClose = TRUE
    ))
  }, ignoreInit = TRUE)

  observeEvent(input$heatmap_metric, {
    req(!is.null(heatmap_data$z_ha))
    metric <- input$heatmap_metric
    thr    <- heatmap_data$thr
    joint  <- heatmap_data$n_cols_val > 1
    ha_lbl <- if (joint) "jH<sub>A</sub>" else "H<sub>A</sub>"
    h0_lbl <- if (joint) "jH₀" else "H₀"
    if (metric == "ha_ubm") {
      p <- build_heatmap_plot(heatmap_data$z_ha,
        metric_label   = paste0("Probability of BF(", ha_lbl, " vs UBM) > ", fmt(thr)),
        colorbar_title = paste0("Probability of BF(", ha_lbl, " vs UBM) > ", fmt(thr)),
        thr = thr, n_vals = heatmap_data$n_vals, n_cols_val = heatmap_data$n_cols_val)
    } else if (metric == "ha_h0") {
      p <- build_heatmap_plot(heatmap_data$z_h0,
        metric_label   = paste0("Probability of BF(", ha_lbl, " vs ", h0_lbl, ") > ", fmt(thr)),
        colorbar_title = paste0("Probability of BF(", ha_lbl, " vs ", h0_lbl, ") > ", fmt(thr)),
        thr = thr, n_vals = heatmap_data$n_vals, n_cols_val = heatmap_data$n_cols_val)
    } else {
      p <- build_heatmap_plot(heatmap_data$z_freq,
        metric_label   = freq_full_name(heatmap_data$n_cols_val),
        colorbar_title = freq_metric_name(heatmap_data$n_cols_val),
        thr = thr, n_vals = heatmap_data$n_vals, n_cols_val = heatmap_data$n_cols_val)
    }
    heatmap_rv(p)
  }, ignoreInit = TRUE)

  # ---- N-finder --------------------------------------------------------------
  observeEvent(input$nf_run, {
    req(is.finite(input$nf_target), input$nf_target > 0, input$nf_target < 1)
    req(is.finite(input$nf_max_n),  as.integer(input$nf_max_n) >= 1)
    req(is.finite(input$alpha),        input$alpha > 0)
    req(is.finite(input$bf_threshold), input$bf_threshold > 0)
    req(is.finite(input$h1_wiggle),    input$h1_wiggle > 0)
    target   <- input$nf_target
    max_n    <- as.integer(input$nf_max_n)
    pred_idx <- max(1L, safe_num(as.integer(isolate(input$n_cols)), 1L))

    nf_mem$nf_target  <- input$nf_target
    nf_mem$nf_max_n   <- input$nf_max_n
    nf_mem$nf_bf_type <- input$nf_bf_type
    nf_k     <- isolate(input$bf_threshold)
    log_thr  <- log(nf_k)
    bf_type  <- if (!is.null(input$nf_bf_type)) input$nf_bf_type else "ha_vs_ubm"
    w_tol    <- 10 ^ safe_num(as.numeric(input$w_tol_exp), -6)
    min_sep  <- safe_num(isolate(input$h1_wiggle), 0.0000000001)

    # Build column settings from per-prediction inputs (editable in Sample Size tab).
    bf_cols <- lapply(seq_len(pred_idx), function(i) {
      hyp    <- get_effective_hypotheses(i)
      p_ctrl <- input[[paste0("nf_p_ctrl_", i)]] %||% (stored[[paste0("col_", i, "_p_ctrl")]] %||% 0.5)
      p_exp  <- input[[paste0("nf_p_exp_",  i)]] %||% (stored[[paste0("col_", i, "_p_exp")]]  %||% 0.6)
      h1_rel  <- input[[paste0("nf_h1_rel_", i)]] %||% hyp$h1_relation
      theta_0 <- input[[paste0("nf_h1_ref_", i)]] %||% hyp$h0_ref
      h0_rel  <- if (identical(h1_rel, "≥")) "≤" else "≥"
      h0_ref  <- theta_0
      h1_ref  <- theta_0 + if (identical(h1_rel, "≥")) min_sep else -min_sep
      list(
        p_ctrl = p_ctrl, p_exp = p_exp,
        h0_ref = h0_ref, h0_relation = h0_rel,
        h1_ref = h1_ref, h1_relation = h1_rel,
        alpha_eff = if (isTRUE(input$use_bonferroni)) input$alpha / pred_idx else input$alpha
      )
    })

    # Memoised BF evaluator: cache results by N so repeated calls (feasibility
    # check + binary search loop + actual_bayes confirmation) cost nothing extra.
    bf_cache <- new.env(hash = TRUE, parent = emptyenv())
    eval_bf_full <- function(n) {
      key <- as.character(n)
      if (exists(key, envir = bf_cache, inherits = FALSE))
        return(get(key, envir = bf_cache, inherits = FALSE))
      conv_h_val <- as.numeric(isolate(input$conv_h) %||% 0.01)
      quad_G_val <- isolate(input$quad_G) %||% "auto"
      p <- list(r = 1, n_value = n, n_cols = pred_idx,
                log_thr = log_thr, n_draw = 0L, w_tol = w_tol,
                conv_h = conv_h_val, quad_G = quad_G_val, cols = bf_cols)
      result <- tryCatch(compute_row_from_params(p), error = function(e) NULL)
      assign(key, result, envir = bf_cache, inherits = FALSE)
      result
    }

    # Lightweight frequentist evaluation — skips all BF machinery, only calls
    # two_group_power_exact (a simple exact binomial computation)
    eval_freq_only <- function(n) {
      tryCatch(
        combine_powers(vapply(seq_len(pred_idx), function(c) {
          col <- bf_cols[[c]]
          alternative_val <- if (identical(col$h1_relation, "≥")) "greater" else "less"
          two_group_power_exact(
            n_ctrl = n, n_exp = n,
            p_ctrl = col$p_ctrl, p_exp = col$p_exp,
            alpha = col$alpha_eff, alternative = alternative_val,
            delta = col$h0_ref %||% 0, w_tol = w_tol
          )
        }, numeric(1)), isolate(input$conv_rule) %||% "all"),
        error = function(e) NA_real_
      )
    }

    use_par  <- isTRUE(input$use_parallel)
    nf_cores <- if (use_par) max(1L, parallel::detectCores(logical = FALSE) - 1L) else 1L
    session$sendCustomMessage("show_computing_overlay",
      list(title = "Searching for minimum N...",
           sub = if (use_par && nf_cores > 1) paste0("Using ", nf_cores, " cores") else "Single core"))
    on.exit(session$sendCustomMessage("hide_computing_overlay", list()), add = TRUE)

    # Search helper: multi-round parallel bisection.
    # Each round evaluates n_cores interior points in parallel, narrowing the bracket
    # by a factor of ~n_cores per round → converges in log_{n_cores}(max_n) parallel
    # rounds instead of log_2(max_n) sequential steps. With n_cores=1 falls back to
    # plain binary search.
    # par_map: optional function(pts) -> list of scalar values (same shape as mclapply output).
    # When provided, used instead of mclapply in the parallel branch so Windows socket
    # workers can be used (closures can't be exported to socket workers; par_map bundles
    # pure compute_row_from_params calls instead).
    nf_search <- function(eval_fn, max_n, n_cores, par_map = NULL, scan_first = FALSE) {
      top <- eval_fn(max_n)
      lo <- 1L; hi <- as.integer(max_n)
      top_ok <- !is.na(top) && top >= target
      if (scan_first || !top_ok) {
        # Power need not be monotone in N: when an assumed effect lies outside H_A it
        # first rises and then falls again. So look for the smallest N that reaches the
        # target on a coarse log-spaced grid first (always when scan_first, otherwise
        # only if the target is missed at max_n), then bisect from the first hit.
        grid <- unique(as.integer(round(exp(seq(0, log(max_n), length.out = 25L)))))
        grid <- grid[grid < max_n]
        hit  <- NA_integer_
        for (g in grid) {
          v <- eval_fn(g)
          if (!is.na(v) && v >= target) { hit <- g; break }
        }
        if (is.na(hit)) {
          if (!top_ok) return(NA_integer_)
          lo <- if (length(grid)) max(grid) else 1L
        } else {
          below <- grid[grid < hit]
          lo <- if (length(below)) max(below) else 1L
          hi <- hit
        }
      }
      while (hi - lo > 1L) {
        n_pts <- min(n_cores, hi - lo - 1L)
        pts   <- unique(as.integer(round(
          seq(lo, hi, length.out = n_pts + 2L)[-c(1L, n_pts + 2L)]
        )))
        pts <- pts[pts > lo & pts < hi]
        if (length(pts) == 0L) break
        if (length(pts) == 1L || n_cores <= 1L) {
          # Single point — no need to fork
          val <- eval_fn(pts[1L])
          if (!is.na(val) && val >= target) hi <- pts[1L] else lo <- pts[1L]
        } else {
          raw  <- if (!is.null(par_map)) par_map(pts) else
                  parallel::mclapply(as.list(pts), eval_fn, mc.cores = length(pts))
          vals <- vapply(raw, function(v)
            if (is.null(v) || is.na(v)) NA_real_ else as.numeric(v), numeric(1))
          above <- which(!is.na(vals) & vals >= target)
          if (length(above) == 0L) {
            lo <- pts[length(pts)]
          } else {
            idx <- min(above)
            hi  <- pts[idx]
            if (idx > 1L) lo <- pts[idx - 1L]
          }
        }
      }
      hi
    }

    bf_prop <- function(r) {
      if (is.null(r)) return(NA_real_)
      s <- r$summaries[[pred_idx]]
      if (bf_type == "ha_vs_h0") s$prop_above_threshold_ratio else s$prop_above_threshold
    }

    # Stability check: binomial power can oscillate (zig-zag) with n due to discreteness.
    # After finding a candidate n, verify power stays >= target for 10 consecutive additional
    # observations. If it dips, advance past the dip and recheck (Kelter & Pawel, 2025).
    # Returns list(n = <final n>, adjusted = <TRUE if candidate was bumped up>).
    nf_stabilize <- function(n_candidate, eval_fn, max_n, label = "") {
      if (is.na(n_candidate)) return(list(n = NA_integer_, adjusted = FALSE))
      n <- n_candidate
      adjusted <- FALSE
      repeat {
        check_ns <- seq(n + 1L, min(n + 10L, max_n))
        dip <- which(vapply(check_ns, function(nc) {
          v <- eval_fn(nc); is.na(v) || v < target
        }, logical(1)))
        if (length(dip) == 0L) break
        adjusted <- TRUE
        n <- check_ns[dip[1L]]
        if (n >= max_n) { n <- NA_integer_; break }
        while (n <= max_n) {
          v <- eval_fn(n)
          if (!is.na(v) && v >= target) break
          n <- n + 1L
        }
        if (n > max_n) { n <- NA_integer_; break }
      }
      if (adjusted) message("[oscillation check] ", label, ": bumped N from ", n_candidate, " to ", n)
      list(n = n, adjusted = adjusted)
    }

    # For an assumed effect outside H_A, support is not monotone in N. Describe the
    # window of N that reaches the target and the (approximate) maximum.
    nf_window <- function(eval_fn, n_first, max_n, target) {
      ns <- unique(as.integer(round(n_first * 1.3^(0:60))))
      ns <- ns[ns <= max_n]
      seen <- integer(0); vals <- numeric(0)
      n_ok_last <- n_first; n_fail <- NA_integer_
      for (m in ns) {
        v <- eval_fn(m); seen <- c(seen, m); vals <- c(vals, v)
        if (!is.na(v) && v >= target) n_ok_last <- m else { n_fail <- m; break }
      }
      i  <- which.max(vals)
      lo <- if (i > 1L) seen[i - 1L] else seen[i]
      hi <- if (i < length(seen)) seen[i + 1L] else seen[i]
      cand <- unique(as.integer(round(seq(lo, hi, length.out = min(15L, hi - lo + 1L)))))
      cv   <- vapply(cand, eval_fn, numeric(1))
      j    <- which.max(cv)
      n_upper <- NA_integer_
      if (!is.na(n_fail)) {
        a <- n_ok_last; b <- n_fail
        while (b - a > 1L) { m <- (a + b) %/% 2L; if (isTRUE(eval_fn(m) >= target)) a <- m else b <- m }
        n_upper <- a
      }
      list(n_peak = cand[j], v_peak = cv[j], n_upper = n_upper)
    }

    # Frequentist search first — near-instant (pure pbinom, no BF computation).
    freq_res      <- nf_stabilize(nf_search(eval_freq_only, max_n, 1L), eval_freq_only, max_n, "conventional power")
    n_freq        <- freq_res$n
    freq_adjusted <- freq_res$adjusted

    # BF search: use n_freq as the upper bound when possible.
    # BF power almost always reaches the target at a smaller N than statistical power
    # (the whole point of the paper), so searching [1, n_freq] instead of [1, max_n]
    # makes each eval_bf_full call cheaper (O(N²) outcome pairs) and needs fewer rounds.
    bf_eval <- function(n) bf_prop(eval_bf_full(n))

    # Cross-platform parallel map for bisection: packs each candidate N into a plain
    # param list and dispatches via par_lapply (which uses a socket cluster on Windows).
    # Avoids passing a closure to socket workers, which cannot inherit the reactive env.
    conv_h_nf  <- as.numeric(isolate(input$conv_h) %||% 0.01)
    quad_G_nf  <- isolate(input$quad_G) %||% "auto"

    # On Windows, build ONE cluster and reuse it across every bisection round below,
    # instead of letting par_lapply spin up/tear down a fresh cluster on each call —
    # that per-round startup cost otherwise dominates the runtime for large k.
    shared_cl <- if (.Platform$OS.type == "windows" && use_par && nf_cores > 1)
      make_win_cluster(nf_cores, .worker_fns, envir = environment())
    else NULL
    if (!is.null(shared_cl)) on.exit(parallel::stopCluster(shared_cl), add = TRUE)

    bf_par_map <- function(pts) {
      items <- lapply(pts, function(n)
        list(r = 1, n_value = n, n_cols = pred_idx, log_thr = log_thr,
             n_draw = 0L, w_tol = w_tol, conv_h = conv_h_nf, quad_G = quad_G_nf,
             cols = bf_cols))
      res_list <- par_lapply(items, compute_row_from_params, length(pts), .worker_fns, cl = shared_cl)
      lapply(res_list, function(r) {
        if (is.null(r)) return(NA_real_)
        s <- r$summaries[[pred_idx]]
        if (bf_type == "ha_vs_h0") s$prop_above_threshold_ratio else s$prop_above_threshold
      })
    }

    bf_upper       <- if (!is.na(n_freq) && isTRUE(bf_eval(n_freq) >= target)) n_freq else max_n
    bayes_res      <- nf_stabilize(nf_search(bf_eval, bf_upper, nf_cores, bf_par_map, scan_first = outside_ha(pred_idx)), bf_eval, bf_upper, "BF power")
    n_bayes        <- bayes_res$n
    bayes_adjusted <- bayes_res$adjusted
    bf_window <- if (outside_ha(pred_idx) && !is.na(n_bayes)) nf_window(bf_eval, n_bayes, max_n, target) else NULL

    pred_label <- if (pred_idx == 1) "single prediction"
                  else paste0("joint across predictions 1–", pred_idx)

    thr_display <- nf_k
    bf_joint <- bf_metric_name(pred_idx)
    label_bayes <- if (bf_type == "ha_vs_h0")
      paste0(bf_joint, " (", if (pred_idx > 1) "BF(jH<sub>A</sub> vs jH<sub>0</sub>)" else "BF(H<sub>A</sub> vs H<sub>0</sub>)", " > ", thr_display, ")")
    else
      paste0(bf_joint, " (", if (pred_idx > 1) "BF(jH<sub>A</sub> vs UBM)" else "BF(H<sub>A</sub> vs UBM)", " > ", thr_display, ")")
    h0_refs_nf  <- unique(round(vapply(bf_cols, function(col) col$h0_ref %||% 0, numeric(1)), 6))
    h0_lbl_nf   <- if (length(h0_refs_nf) == 1 && h0_refs_nf == 0)
      "θ_t − θ_c = 0"
    else if (length(h0_refs_nf) == 1)
      paste0("θ_t − θ_c = ", h0_refs_nf)
    else
      "θ_t − θ_c = δᵢ (per prediction)"
    label_freq  <- if (pred_idx > 1) freq_full_name(pred_idx, upto = TRUE) else if (outside_ha(pred_idx)) freq_metric_name(pred_idx) else "Conventional power"

    make_row <- function(label, n_val, power_val, total_participants, accent_col) {
      if (is.na(n_val)) {
        tags$tr(
          tags$td(tags$strong(HTML(label))),
          tags$td(colspan = "3",
            tags$span(style = "color:#78350f;", paste0("Not achievable within N = ", max_n)),
            tags$span(style = "color:#374151; font-size:12px; margin-left:6px;",
                      "— try increasing 'Max N to search' or adding more predictions")
          )
        )
      } else {
        tags$tr(
          tags$td(tags$strong(HTML(label))),
          tags$td(style = paste0("color:", accent_col, "; font-weight:600;"), n_val),
          tags$td(paste0(round(power_val * 100, 2), "%")),
          tags$td(style = "color:#374151;", total_participants)
        )
      }
    }

    actual_bayes <- if (!is.na(n_bayes)) bf_prop(eval_bf_full(n_bayes)) else NA_real_
    actual_freq  <- if (!is.na(n_freq)) eval_freq_only(n_freq) else NA_real_

    # Compute BF distributions for violin plot (re-run at n_bayes with n_draw > 0)
    nf_bf_data_rv(NULL)
    if (!is.na(n_bayes)) {
      n_draw_plot <- max(500L, as.integer(isolate(2000L) %||% 2000L))
      conv_h_plot <- as.numeric(isolate(input$conv_h) %||% 0.01)
      quad_G_plot <- isolate(input$quad_G) %||% "auto"
      p_plot <- list(r = 1, n_value = n_bayes, n_cols = pred_idx,
                     log_thr = log_thr, n_draw = n_draw_plot, w_tol = w_tol,
                     conv_h = conv_h_plot, quad_G = quad_G_plot, cols = bf_cols)
      res_plot <- tryCatch(compute_row_from_params(p_plot), error = function(e) NULL)
      if (!is.null(res_plot)) {
        to_log10 <- function(v) { v <- v[is.finite(v)]; v / log(10) }
        s_exact  <- eval_bf_full(n_bayes)$summaries[[pred_idx]]
        nf_bf_data_rv(list(
          log_h0    = to_log10(res_plot$log_bf_h0_cum[,    pred_idx]),
          log_ha    = to_log10(res_plot$log_bf_ha_cum[,    pred_idx]),
          log_ratio = to_log10(res_plot$log_bf_ratio_cum[, pred_idx]),
          log_thr   = log10(nf_k),
          pred_idx  = pred_idx,
          exact_ha_ubm   = s_exact$prop_above_threshold,
          exact_h0_ubm   = NULL,
          exact_ha_h0    = s_exact$prop_above_threshold_ratio,
          med_log10_h0    = log10(s_exact$median_bf_h0),
          med_log10_ha    = log10(s_exact$median_bf_ha),
          med_log10_ratio = log10(s_exact$median_bf_ratio)
        ))
      }
    }

    savings_pct <- if (!is.na(n_bayes) && !is.na(n_freq) && n_freq > 0)
      round((n_freq - n_bayes) / n_freq * 100, 1) else NA_real_
    savings_n   <- if (!is.na(n_bayes) && !is.na(n_freq)) n_freq - n_bayes else NA_integer_

    result_ui <- div(
      style = "margin-top:14px;",
      tags$p(style = "font-size:13px; color:#374151; margin-bottom:2px;",
             paste0("Target: ", round(target * 100, 1), "% — ", pred_label)),
      tags$p(style = "font-size:12px; color:#374151; margin-bottom:6px;",
             "N is the number of participants per group (control and treatment). Total = N × 2 × number of predictions."),
      div(style = "margin-top:14px; padding-top:10px; border-top:2px solid #e5e7eb;",
        tags$table(
          style = "width:100%; border-collapse:collapse; font-size:14px;",
          tags$thead(
            tags$tr(style = "border-bottom:2px solid #e5e7eb;",
              tags$th(style = "text-align:left; padding:6px 8px;", "Method"),
              tags$th(style = "text-align:left; padding:6px 8px;", if (outside_ha(pred_idx)) "First N" else "Min N"),
              tags$th(style = "text-align:left; padding:6px 8px;", if (outside_ha(pred_idx)) "Actual support" else "Actual power"),
              tags$th(style = "text-align:left; padding:6px 8px;", "Total participants")
            )
          ),
          tags$tbody(
            make_row(label_bayes,
                     n_bayes, actual_bayes,
                     if (!is.na(n_bayes)) paste0(n_bayes * 2 * pred_idx,
                       " (", n_bayes, " × 2 × ", pred_idx, ")") else "—",
                     "#16a34a"),
            make_row(label_freq,
                     n_freq,  actual_freq,
                     if (!is.na(n_freq))  paste0(n_freq  * 2 * pred_idx,
                       " (", n_freq,  " × 2 × ", pred_idx, ")") else "—",
                     "#2563eb")
          )
        ),
        if (!is.na(savings_pct) && savings_n > 0)
          div(style = "margin-top:10px; padding:8px 12px; background:#f0fdf4; border:1px solid #bbf7d0; border-radius:6px; font-size:13px; color:#14532d;",
              tags$strong(paste0(savings_pct, "% fewer participants ")),
              paste0("with the joint Bayes factor design vs. conventional power analysis",
                     " — saving ", savings_n * 2 * pred_idx, " participants in total",
                     " (", savings_n, " fewer per group per prediction)"))
        else if (!is.na(savings_pct) && savings_n <= 0) {
          ratio_lbl <- if (!is.na(n_bayes) && !is.na(n_freq) && n_freq > 0)
            paste0("1 : ", round(n_bayes / n_freq, 2))
          else "—"
          div(style = "margin-top:10px; padding:8px 12px; background:#fefce8; border:1px solid #fde68a; border-radius:6px; font-size:13px; color:#78350f;",
              "Conventional vs. Bayes factor design: ",
              tags$strong(ratio_lbl),
              " — conventional power analysis requires fewer participants here.")
        }
      ),
      if (!is.null(bf_window))
        div(style = "margin-top:8px; padding:6px 10px; background:#f0f9ff; border:1px solid #bae6fd; border-radius:6px; font-size:12px; color:#0c4a6e;",
            HTML(paste0(
              "&#9432; <strong>Caution: not a sample-size recommendation.</strong> An assumed effect lies outside H<sub>A</sub>, so at least one prediction is false in this scenario. ",
              "The joint Bayes factor can still favour jH<sub>A</sub> over the UBM at moderate N, because the correct predictions raise the product faster than the wrong one lowers it. This holds from N = ", n_bayes,
              if (!is.na(bf_window$n_upper)) paste0(" up to about N = ", bf_window$n_upper, " per prediction")
              else paste0(" up to the largest N checked (", max_n, ")"),
              " (maximum about ", round(bf_window$v_peak * 100, 1), "% at about N = ", bf_window$n_peak, ") and reverses for larger N. ",
              "A high joint Bayes factor does not show that every prediction is correct; check the single-prediction Bayes factors."
            ))),
      if (bayes_adjusted || freq_adjusted)
        div(style = "margin-top:8px; padding:6px 10px; background:#f0f9ff; border:1px solid #bae6fd; border-radius:6px; font-size:12px; color:#0c4a6e;",
            HTML(paste0(
              "&#9432; ",
              if (bayes_adjusted && freq_adjusted)
                paste0("The reported N was adjusted for oscillation (", sub("Bayes factor", "BF", bf_joint), " &amp; conventional power)")
              else if (bayes_adjusted)
                paste0("The reported ", sub("Bayes factor", "BF", bf_joint), " N was adjusted for oscillation")
              else
                "The reported conventional power N was adjusted for oscillation",
              ": in discrete binomial models, power can zig-zag as N increases, so the first N that meets the target may be followed by a drop, even with larger N. ",
              "The app computes the smallest N for which power stays at or above the target at N+1, N+2, ..., N+10."
            ))),
      if (!is.na(n_bayes))
        div(style = "margin-top:18px; padding-top:10px; border-top:2px solid #e5e7eb;",
          div(style = "margin-bottom:6px; font-size:11px; font-weight:700; color:#374151; letter-spacing:0.06em; text-transform:uppercase;",
              paste0("BF distribution at N = ", n_bayes, "")),
          div(style = "margin-bottom:4px;",
            radioButtons("nf_bf_plot_type", NULL,
              choiceNames  = if (pred_idx > 1)
                list(HTML("BF(jH<sub>A</sub> vs UBM)"),
                     HTML("BF(H₀ vs UBM)"),
                     HTML("BF(jH<sub>A</sub> vs jH<sub>0</sub>)"))
              else
                list(HTML("BF(H<sub>A</sub> vs UBM)"),
                     HTML("BF(H₀ vs UBM)"),
                     HTML("BF(H<sub>A</sub> vs H<sub>0</sub>)")),
              choiceValues = list("ha_vs_ubm", "h0_vs_ubm", "ha_vs_h0"),
              selected = nf_mem$nf_bf_plot_type %||% "ha_vs_ubm", inline = TRUE)
          ),
          plotOutput("nf_bf_violin", height = "260px")
        )
    )
    nf_result_rv(result_ui)
    nf_results_valid(TRUE)
  }, ignoreInit = TRUE)

  observe({
    if (!is.null(nf_result_rv()) && !isTRUE(nf_results_valid())) {
      shinyjs::show("nf_stale_warning")
    } else {
      shinyjs::hide("nf_stale_warning")
    }
  })

  # ---- Download PDF (APA table) -----------------------------------------------
  output$download_results_docx <- downloadHandler(
    filename = function() paste0("bf_power_results_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"),
    content  = function(file) {
      req(results_valid())
      n_rows <- isolate(input$n_rows)
      n_cols <- isolate(input$n_cols)
      thr    <- isolate(input$bf_threshold)
      alpha  <- safe_num(isolate(input$alpha), 0.05)

      fmt_pct <- function(x) if (is.na(x) || !is.finite(x)) "---" else paste0(round(x * 100, 1), "\\%")
      fmt_bf  <- function(x) {
        if (is.na(x) || !is.finite(x) || x <= 0) return("---")
        ex <- floor(log10(x))
        if (ex == 0) return(as.character(round(x, 1)))
        m <- round(x / 10^ex, 1)
        paste0("$", m, " \\times 10^{", ex, "}$")
      }
      get_at <- function(row_obj, p) {
        s <- if (length(row_obj$summaries) >= p) row_obj$summaries[[p]] else NULL
        fp <- if (!is.null(row_obj) && length(row_obj$power_values) >= p) row_obj$power_values[p] else NA_real_
        list(bf = fmt_pct(if (!is.null(s)) s$prop_above_threshold else NA_real_),
             freq = fmt_pct(fp),
             med  = fmt_bf (if (!is.null(s)) s$median_bf_ha else NA_real_))
      }

      p_1 <- 1L
      p_h <- max(2L, round(n_cols / 2))
      p_f <- n_cols
      milestones <- unique(c(p_1, p_h, p_f))
      n_mil <- length(milestones)

      df <- do.call(rbind, Filter(Negate(is.null), lapply(seq_len(n_rows), function(r) {
        row_obj <- get_row_sim(paste0("row_sim_", r))
        if (is.null(row_obj)) return(NULL)
        vals <- unlist(lapply(milestones, function(p) {
          g <- get_at(row_obj, p); c(g$bf, g$freq, g$med)
        }))
        as.data.frame(t(c(r, row_obj$n_value, vals)), stringsAsFactors = FALSE)
      })))

      mil_labels <- vapply(milestones, function(m) {
        if (m == 1L) "1 prediction" else paste0(m, " predictions")
      }, character(1))
      spanners <- paste(vapply(seq_along(milestones), function(i) {
        paste0("\\multicolumn{3}{c}{", mil_labels[i], "}")
      }, character(1)), collapse = " & ")

      cmidrules <- paste(vapply(seq_len(n_mil), function(i) {
        s <- 3 + (i-1)*3
        paste0("\\cmidrule(lr){", s, "-", s+2, "}")
      }, character(1)), collapse = " ")

      bf_name_tex <- bf_metric_name(n_cols)
      grp_hdr <- paste(rep(paste0(sub("Bayes factor", "BF", bf_name_tex), " & Conv.\\ power & Median BF"), n_mil), collapse = " & ")
      col_spec <- paste0("cc", paste(rep("ccc", n_mil), collapse=""))

      # Build a description of the frequentist null from the stored column params
      h0_refs_pdf <- unique(round(vapply(seq_len(n_cols), function(c) {
        isolate(input[[paste0("col_", c, "_h0_ref")]]) %||% 0
      }, numeric(1)), 6))
      freq_null_lbl <- if (length(h0_refs_pdf) == 1 && h0_refs_pdf == 0)
        "$\\theta_t - \\theta_c = 0$"
      else if (length(h0_refs_pdf) == 1)
        paste0("$\\theta_t - \\theta_c = ", h0_refs_pdf, "$")
      else
        "$\\theta_t - \\theta_c = \\delta_i$ (varies per prediction)"

      note_txt <- paste0(
        "\\textit{Note.} Each row is one sample-size scenario ($N$ per group). ",
        "Columns show results at 1, approximately half, and all predictions (joint). ",
        bf_name_tex, " = proportion of outcomes with $\\mathrm{BF}(H_A~\\mathrm{vs~UBM}) >", thr, "$. ",
        "Conventional power = probability all tests significant at $H_0$: ", freq_null_lbl, " (two-proportion $z$-test). ",
        "Median BF = median $\\mathrm{BF}(H_A~\\mathrm{vs~UBM})$ weighted by outcome probability. ",
        "$\\alpha = ", alpha, "$."
      )

      n_total_cols <- 2 + n_mil * 3
      cont_hdr <- paste0(
        "\\multicolumn{", n_total_cols, "}{l}{\\footnotesize\\textit{(continued)}} \\\\\n",
        "\\toprule\n",
        "Scenario & $N$ & ", spanners, " \\\\\n",
        cmidrules, "\n",
        " & & ", grp_hdr, " \\\\\n",
        "\\midrule\n"
      )
      tex <- paste0(
        "\\documentclass[11pt]{article}\n",
        "\\usepackage[landscape, margin=0.5in]{geometry}\n",
        "\\usepackage{booktabs}\n",
        "\\usepackage{textcomp}\n",
        "\\usepackage{amsmath}\n",
        "\\usepackage{longtable}\n",
        "\\usepackage{caption}\n",
        "\\captionsetup{labelfont=bf, textfont=it, labelsep=newline, singlelinecheck=false, justification=raggedright}\n",
        "\\setlength{\\tabcolsep}{5pt}\n",
        "\\begin{document}\n",
        "\\small\n",
        "\\begin{longtable}[c]{", col_spec, "}\n",
        "\\caption{Power Analysis Results} \\\\\n",
        "\\toprule\n",
        "Scenario & $N$ & ", spanners, " \\\\\n",
        cmidrules, "\n",
        " & & ", grp_hdr, " \\\\\n",
        "\\midrule\n",
        "\\endfirsthead\n",
        cont_hdr,
        "\\endhead\n",
        "\\midrule\n",
        "\\multicolumn{", n_total_cols, "}{r}{\\footnotesize\\textit{(continued on next page)}} \\\\\n",
        "\\endfoot\n",
        "\\bottomrule\n",
        "\\multicolumn{", n_total_cols, "}{p{\\linewidth}}{\\footnotesize ", note_txt, "} \\\\\n",
        "\\endlastfoot\n"
      )
      for (i in seq_len(nrow(df)))
        tex <- paste0(tex, paste(as.character(df[i,]), collapse=" & "), " \\\\\n")
      tex <- paste0(tex,
        "\\end{longtable}\n",
        "\\end{document}\n"
      )

      tmp_dir  <- tempdir()
      tex_file <- file.path(tmp_dir, "apa_table.tex")
      writeLines(tex, tex_file)
      system2("pdflatex",
              args = c("-interaction=nonstopmode", paste0("-output-directory=", tmp_dir), tex_file),
              stdout = FALSE, stderr = FALSE)
      pdf_out <- file.path(tmp_dir, "apa_table.pdf")
      if (file.exists(pdf_out)) {
        zip_file <- file.path(tmp_dir, "apa_table_download.zip")
        withr::with_dir(tmp_dir, zip(zip_file, files = c("apa_table.pdf", "apa_table.tex")))
        file.copy(zip_file, file, overwrite = TRUE)
      }
    }
  )

  # ---- Download CSV ----------------------------------------------------------
  output$download_results <- downloadHandler(
    filename = function() paste0("bf_power_results_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content  = function(file) {
      req(has_results())
      n_rows <- isolate(input$n_rows)
      n_cols <- isolate(input$n_cols)

      rows <- lapply(seq_len(n_rows), function(r) {
        row_obj <- get_row_sim(paste0("row_sim_", r))
        if (is.null(row_obj)) return(NULL)
        lapply(seq_len(n_cols), function(c) {
          s <- if (length(row_obj$summaries) >= c) row_obj$summaries[[c]] else NULL
          hyp <- isolate(get_effective_hypotheses(c))
          data.frame(
            scenario              = r,
            prediction            = c,
            N                     = row_obj$n_value,
            p_ctrl                = isolate(stored[[paste0("col_", c, "_p_ctrl")]]),
            p_exp                 = isolate(stored[[paste0("col_", c, "_p_exp")]]),
            h0_relation           = hyp$h0_relation,
            h0_ref                = hyp$h0_ref,
            h1_relation           = hyp$h1_relation,
            h1_ref                = hyp$h1_ref,
            freq_power            = if (!is.null(row_obj)) row_obj$power_values[c] else NA_real_,
            prop_bf_above_thr     = if (!is.null(s)) s$prop_above_threshold else NA_real_,
            mean_bf_h0_vs_ubm     = if (!is.null(s)) s$mean_bf_h0           else NA_real_,
            mean_bf_ha_vs_ubm     = if (!is.null(s)) s$mean_bf_ha           else NA_real_,
            mean_bf_ha_vs_h0      = if (!is.null(s)) s$mean_bf_ratio        else NA_real_,
            median_bf_h0_vs_ubm   = if (!is.null(s)) s$median_bf_h0         else NA_real_,
            median_bf_ha_vs_ubm   = if (!is.null(s)) s$median_bf_ha         else NA_real_,
            median_bf_ha_vs_h0    = if (!is.null(s)) s$median_bf_ratio      else NA_real_,
            bf_threshold          = isolate(input$bf_threshold),
            stringsAsFactors = FALSE
          )
        })
      })

      df <- do.call(rbind, do.call(c, Filter(Negate(is.null), rows)))
      write.csv(df, file, row.names = FALSE)
    }
  )

  # ---- Download PDF: BF boxplot -----------------------------------------------
  output$dl_bf_boxplot <- downloadHandler(
    filename = function() {
      paste0("bf_boxplot_", gsub("[^a-zA-Z0-9]", "_", hist_data$modal_title), ".pdf")
    },
    content = function(file) {
      req(!is.null(hist_data$log_h0))

      j <- hist_data$bf_prefix
      p1 <- make_gg_violin(hist_data$log_h0,    paste0("BF(", j, "H<sub>0</sub> vs UBM)"),
                           "#cbd5e1", "#334155", hist_data$log_thr,
                           exact_median_log10 = hist_data$med_log10_h0)
      p2 <- make_gg_violin(hist_data$log_ha,    paste0("BF(", j, "H<sub>A</sub> vs UBM)"),
                           "#ccfbf1", "#0b5c55", hist_data$log_thr,
                           exact_pct_above = hist_data$exact_ha_ubm,
                           exact_median_log10 = hist_data$med_log10_ha)
      p3 <- make_gg_violin(hist_data$log_ratio, paste0("BF(", j, "H<sub>A</sub> vs ", j, "H<sub>0</sub>)"),
                           "#fef3c7", "#78350f", hist_data$log_thr,
                           exact_pct_above = hist_data$exact_ha_h0,
                           exact_median_log10 = hist_data$med_log10_ratio)

      combined <- patchwork::wrap_plots(p1, p2, p3, nrow = 3, ncol = 1)

      # Portrait PDF: 3 stacked panels, no overall title
      grDevices::cairo_pdf(file, width = 8, height = 9)
      print(combined)
      grDevices::dev.off()
    }
  )

  # ---- Shared helpers for base-R PDF plots ------------------------------------
  make_pdf_setup <- function() {
    list(
      n_rows   = isolate(input$n_rows),
      n_cols   = isolate(input$n_cols),
      thr      = isolate(input$bf_threshold),
      pal      = c("#0b5c55","#334155","#78350f","#7c3aed","#be123c",
                   "#0e7490","#4d7c0f","#a21caf","#1d4ed8","#9f1239"),
      heat_cols = colorRampPalette(c("#dc2626","#facc15","#22c55e"))(100)
    )
  }
  # Long legend names would run off the right edge of the PDF: break them into short lines.
  wrap_pdf_label <- function(x, width = 30) {
    vapply(x, function(s) paste(strwrap(s, width), collapse = "\n"), character(1), USE.NAMES = FALSE)
  }

  pdf_open <- function(file, width = 10, height = 6.5) {
    if (isTRUE(capabilities("cairo"))) cairo_pdf(file, width = width, height = height)
    else                                pdf(file, width = width, height = height, useDingbats = FALSE)
  }

  # ---- Download PDF: heatmap --------------------------------------------------
  output$dl_heatmap <- downloadHandler(
    filename = function() {
      paste0("heatmap_k", isolate(input$bf_threshold), "_",
             format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
    },
    content = function(file) {
      req(!is.null(heatmap_data$z_ha))
      s         <- make_pdf_setup()
      thr       <- heatmap_data$thr
      metric    <- isolate(input$heatmap_metric)
      z_mat     <- switch(metric,
                     ha_h0  = heatmap_data$z_h0,
                     freq   = heatmap_data$z_freq,
                     heatmap_data$z_ha)
      n_vals    <- heatmap_data$n_vals
      n_rows    <- nrow(z_mat)
      n_cols    <- ncol(z_mat)
      ha_txt  <- if (n_cols > 1) "jHA" else "HA"
      h0_txt  <- if (n_cols > 1) "jH0" else "H0"
      thr_lbl   <- switch(metric,
                     ha_h0  = paste0("BF(", ha_txt, " vs ", h0_txt, ") > ", round(thr, 2)),
                     freq   = freq_full_name(n_cols),
                     paste0("BF(", ha_txt, " vs UBM) > ", round(thr, 2)))
      heat_cols <- s$heat_cols

      pdf_open(file, width = 10, height = 6.5)
      old_par <- par(no.readonly = TRUE)
      on.exit({ par(old_par); dev.off() }, add = TRUE)

      left_mar <- max(nchar(n_vals)) * 0.55 + 2
      par(mar = c(4.5, left_mar, 1, 6.5), las = 1, family = "sans", cex = 0.9)
      image(x = seq_len(n_cols), y = seq_len(n_rows), z = t(z_mat),
            col = heat_cols, zlim = c(0, 1),
            xlab = "Joint across predictions 1 to k", ylab = "Sample size per group per prediction",
            main = "", axes = FALSE)
      axis(1, at = seq_len(n_cols), cex.axis = 0.8)
      axis(2, at = seq_len(n_rows), labels = n_vals, cex.axis = 0.8)
      box()
      usr    <- par("usr")
      bar_x0 <- grconvertX(par("plt")[2] + 0.015, from = "nfc", to = "user")
      bar_x1 <- grconvertX(par("plt")[2] + 0.04,  from = "nfc", to = "user")
      lab_dx <- grconvertX(par("plt")[2] + 0.05,  from = "nfc", to = "user")
      bar_y  <- seq(usr[3], usr[4], length.out = 101)
      for (i in seq_len(100))
        rect(bar_x0, bar_y[i], bar_x1, bar_y[i + 1],
             col = heat_cols[i], border = NA, xpd = TRUE)
      rect(bar_x0, bar_y[1], bar_x1, bar_y[101], xpd = TRUE)
      text(lab_dx, c(bar_y[1], bar_y[51], bar_y[101]),
           c("0", "0.5", "1"), xpd = TRUE, cex = 0.75, adj = 0)
      bar_lbl <- if (identical(metric, "freq")) thr_lbl else paste0(prob_axis_name(n_cols), " of ", thr_lbl)
      mtext(bar_lbl, side = 4, line = 4.8, las = 0, cex = 0.8)
    }
  )

  # ---- Download PDF: all scenarios overlay ------------------------------------
  output$dl_all_curves <- downloadHandler(
    filename = function() {
      paste0("power_all_k", isolate(input$bf_threshold), "_",
             format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
    },
    content = function(file) {
      req(results_valid())
      s       <- make_pdf_setup()
      n_rows  <- s$n_rows; n_cols <- s$n_cols; thr <- s$thr; pal <- s$pal
      row_objs <- lapply(seq_len(n_rows), function(r)
        isolate(get_row_sim(paste0("row_sim_", r))))
      n_vals  <- vapply(row_objs, function(ro)
        if (!is.null(ro)) paste0("N=", ro$n_value, "") else "N=?", character(1))
      bf_vec  <- function(ro) vapply(seq_len(n_cols), function(c)
        if (length(ro$summaries) >= c) ro$summaries[[c]]$prop_above_threshold
        else NA_real_, numeric(1))
      valid_rows <- which(!vapply(row_objs, is.null, logical(1)))
      n_scen     <- length(valid_rows)
      pdf_open(file, width = 10, height = 6.5)
      old_par <- par(no.readonly = TRUE)
      on.exit({ par(old_par); dev.off() }, add = TRUE)

      right_mar <- if (n_scen > 10) 20 else 15
      par(mar = c(5, 5.5, 4, right_mar), las = 0, family = "sans", cex = 1.2)
      plot(NULL, xlim = c(1, n_cols), ylim = c(0, 1),
           xlab = "Joint across predictions 1 to k", ylab = prob_axis_name(n_cols),
           main = "",
           xaxt = "n")
      axis(1, at = seq_len(n_cols))
      abline(h = c(0.2, 0.5, 0.8), col = "#e3e9f2", lty = 3)
      for (r in valid_rows) {
        col_r <- pal[((r - 1) %% length(pal)) + 1]
        ro_r  <- row_objs[[r]]
        lines(seq_len(n_cols), bf_vec(ro_r), lwd = 2, col = col_r)
        points(seq_len(n_cols), bf_vec(ro_r), pch = 19, cex = 0.85, col = col_r)
        lines(seq_len(n_cols), ro_r$power_values[seq_len(n_cols)], lwd = 2, lty = 2, col = col_r)
        points(seq_len(n_cols), ro_r$power_values[seq_len(n_cols)], pch = 23, cex = 0.85, col = col_r, bg = "white")
      }
      if (n_scen > 0) {
        legend_right <- function(...) {
          x_leg <- grconvertX(par("plt")[2] + 0.015, from = "nfc", to = "user")
          y_leg <- grconvertY(par("plt")[4],          from = "nfc", to = "user")
          legend(x_leg, y_leg, xpd = TRUE, bty = "n", ...)
        }
        legend_right(legend = n_vals[valid_rows], lwd = 2, pch = 19,
                     cex = 1.0, col = pal[((valid_rows - 1) %% length(pal)) + 1],
                     ncol = if (n_scen > 10) 2L else 1L, title = "Sample size per group\nper prediction")
        x_leg  <- grconvertX(par("plt")[2] + 0.015, from = "nfc", to = "user")
        y_leg2 <- grconvertY(par("plt")[3],          from = "nfc", to = "user")
        legend(x_leg, y_leg2, xpd = TRUE, bty = "n", cex = 1.0,
               lwd = 2, lty = c(2, 1), pch = c(23, 19), pt.bg = c("white", NA),
               legend = wrap_pdf_label(c(freq_metric_name(n_cols), bf_legend_name(n_cols))),
               col = "grey30", yjust = 0)
      }
    }
  )

  # ---- Download PDF: single scenario power curve ------------------------------
  output$dl_power_curve <- downloadHandler(
    filename = function() {
      r <- isolate(selected_plot_row())
      ro <- isolate(get_row_sim(paste0("row_sim_", r)))
      n  <- if (!is.null(ro)) ro$n_value else "?"
      paste0("power_scenario", r, "_N", n, "_",
             format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
    },
    content = function(file) {
      req(results_valid())
      s       <- make_pdf_setup()
      n_cols  <- s$n_cols; thr <- s$thr; pal <- s$pal
      r       <- isolate(selected_plot_row())
      ro      <- isolate(get_row_sim(paste0("row_sim_", r)))
      req(!is.null(ro))
      col_r  <- pal[((r - 1) %% length(pal)) + 1]
      n_lbl  <- paste0("N=", ro$n_value)
      bf_vec  <- vapply(seq_len(n_cols), function(c)
        if (length(ro$summaries) >= c) ro$summaries[[c]]$prop_above_threshold
        else NA_real_, numeric(1))

      pdf_open(file, width = 10, height = 6.5)
      old_par <- par(no.readonly = TRUE)
      on.exit({ par(old_par); dev.off() }, add = TRUE)

      x <- seq_len(n_cols)
      par(mar = c(5, 5.5, 4, 15), las = 0, family = "sans", cex = 1.2)
      plot(NULL, xlim = c(1, n_cols), ylim = c(0, 1),
           xlab = "Joint across predictions 1 to k", ylab = prob_axis_name(n_cols),
           main = "", xaxt = "n")
      axis(1, at = x)
      abline(h = c(0.2, 0.5, 0.8), col = "#e3e9f2", lty = 3)
      lines(x, bf_vec, lwd = 2, col = col_r)
      points(x, bf_vec, pch = 19, cex = 0.85, col = col_r)
      lines(x, ro$power_values[seq_len(n_cols)], lwd = 2, lty = 2, col = col_r)
      points(x, ro$power_values[seq_len(n_cols)], pch = 23, cex = 0.85, col = col_r, bg = "white")
      x_leg  <- grconvertX(par("plt")[2] + 0.015, from = "nfc", to = "user")
      y_leg  <- grconvertY(par("plt")[4],          from = "nfc", to = "user")
      y_leg2 <- grconvertY(par("plt")[3],          from = "nfc", to = "user")
      legend(x_leg, y_leg, xpd = TRUE, bty = "n", cex = 1.0,
             legend = n_lbl, col = col_r,
             title = "Sample size per group\nper prediction")
      legend(x_leg, y_leg2, xpd = TRUE, bty = "n", cex = 1.0,
             lwd = 2, lty = c(2, 1), pch = c(23, 19), pt.bg = c("white", NA),
             legend = wrap_pdf_label(c(freq_metric_name(n_cols), bf_legend_name(n_cols))),
             col = "grey30", yjust = 0)
    }
  )

  # ── Data entry tab ────────────────────────────────────────────────────────
  output$de_inputs_ui <- renderUI({
    restore_n_trigger()  # re-render after session restore repopulates `stored`
    unblock_trigger()
    if (isolate(render_blocked())) return(NULL)
    n_pred    <- safe_num(confirmed_n_cols(), 3L)
    nc_global <- stored[["de_nc_global"]] %||% isolate(input$de_nc_global) %||% 20
    nt_global <- stored[["de_nt_global"]] %||% isolate(input$de_nt_global) %||% nc_global
    tagList(
      # ── Global defaults box ──────────────────────────────
      div(class = "de-global-box",
        div(class = "de-global-fields",
          div(class = "de-global-block",
            numericInput("de_nc_global", "N (control)", value = nc_global,
                         min = 1, step = 1, width = "150px")
          ),
          div(class = "de-global-block",
            numericInput("de_nt_global", "N (treatment)", value = nt_global,
                         min = 1, step = 1, width = "150px")
          ),
        ),
        actionButton("de_apply_all", tagList(icon("copy"), " Apply to all"),
                     class = "btn btn-outline-secondary btn-sm", style = "width:auto;")
      ),
      # ── Per-prediction table ──────────────────────────────
      div(style = "margin-top:0.9rem;",
        div(class = "de-section-label", "Per prediction"),
        div(class = "de-pred-table-wrap",
        div(class = "de-pred-header-group",
          tags$span(""),
          tags$span("Control group", class = "de-group-label",
                    style = "grid-column: 2 / 4;"),
          tags$span("Treatment group", class = "de-group-label",
                    style = "grid-column: 4 / 6;"),
        ),
        div(class = "de-pred-header",
          tags$span(""),
          tags$span("Successes"),
          tags$span("N"),
          tags$span("Successes"),
          tags$span("N"),
        ),
        lapply(seq_len(n_pred), function(i) {
          # Prefer a restored value (from a loaded session) over whatever is
          # currently in `input`, since a session restore recreates this UI
          # from scratch and `input` still holds pre-restore/default values.
          cur_kc  <- stored[[paste0("de_kc_", i)]] %||% isolate(input[[paste0("de_kc_",     i)]]) %||% 0
          cur_ke  <- stored[[paste0("de_ke_", i)]] %||% isolate(input[[paste0("de_ke_",     i)]]) %||% 0
          cur_nc  <- stored[[paste0("de_nc_", i)]] %||% isolate(input[[paste0("de_nc_",     i)]]) %||% nc_global
          cur_nt  <- stored[[paste0("de_nt_", i)]] %||% isolate(input[[paste0("de_nt_",     i)]]) %||% nt_global
          div(class = "de-pred-row",
            tags$span(class = "de-pred-label", paste0("Pred. ", i)),
            sr_label(paste0("de_kc_", i), paste0("Observed control-group successes for prediction ", i)),
            numericInput(paste0("de_kc_",     i), NULL, value = cur_kc,
                         min = 0, step = 1, width = "100%"),
            sr_label(paste0("de_nc_", i), paste0("Number of control-group participants for prediction ", i)),
            numericInput(paste0("de_nc_",     i), NULL, value = cur_nc,
                         min = 1, step = 1, width = "100%"),
            sr_label(paste0("de_ke_", i), paste0("Observed treatment-group successes for prediction ", i)),
            numericInput(paste0("de_ke_",     i), NULL, value = cur_ke,
                         min = 0, step = 1, width = "100%"),
            sr_label(paste0("de_nt_", i), paste0("Number of treatment-group participants for prediction ", i)),
            numericInput(paste0("de_nt_",     i), NULL, value = cur_nt,
                         min = 1, step = 1, width = "100%")
          )
        })
        )  # de-pred-table-wrap
      )
    )
  })

  # n_row_1 ↔ de_nc_global (control group; de_nt_global is independent)
  observeEvent(input$n_row_1, {
    v <- input$n_row_1
    if (!is.null(v) && !isTRUE(all.equal(v, isolate(input$de_nc_global), tolerance = 1e-9)))
      updateNumericInput(session, "de_nc_global", value = v)
  }, ignoreNULL = TRUE, ignoreInit = TRUE)

  observeEvent(input$de_nc_global, {
    v <- input$de_nc_global
    if (!is.null(v) && !isTRUE(all.equal(v, isolate(input$n_row_1), tolerance = 1e-9)))
      updateNumericInput(session, "n_row_1", value = v)
  }, ignoreNULL = TRUE, ignoreInit = TRUE)

  observeEvent(input$de_apply_all, {
    n_pred  <- safe_num(isolate(input$n_cols), 3L)
    nc_val  <- isolate(input$de_nc_global) %||% 20
    nt_val  <- isolate(input$de_nt_global) %||% nc_val
    for (i in seq_len(n_pred)) {
      updateNumericInput(session, paste0("de_nc_", i), value = nc_val)
      updateNumericInput(session, paste0("de_nt_", i), value = nt_val)
    }
  })

  output$de_results_ui <- renderUI({
    unblock_trigger()
    if (isolate(render_blocked())) return(NULL)
    n_pred <- safe_num(confirmed_n_cols(), 3L)
    wiggle <- safe_num(input$h1_wiggle, 0.0000000001)
    quad_g <- input$quad_G %||% "auto"
    sort_by <- input$de_sort_by %||% "pred"

    rows <- lapply(seq_len(n_pred), function(i) {
      kc     <- suppressWarnings(as.integer(input[[paste0("de_kc_",     i)]] %||% NA_integer_))
      ke     <- suppressWarnings(as.integer(input[[paste0("de_ke_",     i)]] %||% NA_integer_))
      nc     <- suppressWarnings(as.integer(input[[paste0("de_nc_",     i)]] %||% NA_integer_))
      nt     <- suppressWarnings(as.integer(input[[paste0("de_nt_",     i)]] %||% NA_integer_))
      rel    <- stored[[paste0("col_", i, "_h1_relation")]] %||% "≥"
      ref    <- stored[[paste0("col_", i, "_h1_ref")]]      %||% 0
      h0_rel <- opposite_relation(rel)
      h1_ref <- shift_ref_by_wiggle(ref, rel, wiggle)
      if (any(is.na(c(kc, ke, nc, nt, ref))) ||
          !isTRUE(nc >= 1) || !isTRUE(nt >= 1) ||
          !isTRUE(kc >= 0) || !isTRUE(ke >= 0) ||
          !isTRUE(kc <= nc) || !isTRUE(ke <= nt))
        return(list(idx = i, bf_h0 = NA_real_, bf_ha = NA_real_, bf_ratio = NA_real_, valid = FALSE))
      G <- if (identical(quad_g, "auto")) max(4096L, 64L * ceiling(sqrt(max(nc, nt)))) else as.integer(quad_g)
      bf_h0    <- bf_two_group_single(kc, ke, nc, nt, ref,    h0_rel, G = G)
      bf_ha    <- bf_two_group_single(kc, ke, nc, nt, h1_ref, rel,    G = G)
      bf_ratio <- if (is.finite(bf_h0) && bf_h0 > 0 && is.finite(bf_ha) && bf_ha > 0)
                    bf_ha / bf_h0 else NA_real_
      list(idx = i, bf_h0 = bf_h0, bf_ha = bf_ha, bf_ratio = bf_ratio, valid = TRUE)
    })

    all_valid <- all(sapply(rows, function(r) isTRUE(r$valid)))
    joint_h0  <- if (all_valid) prod(sapply(rows, `[[`, "bf_h0"))    else NA_real_
    joint_ha  <- if (all_valid) prod(sapply(rows, `[[`, "bf_ha"))    else NA_real_
    joint_rat <- if (all_valid) prod(sapply(rows, `[[`, "bf_ratio")) else NA_real_

    # Sort rows
    sort_key <- switch(sort_by,
      h0    = sapply(rows, function(r) if (is.na(r$bf_h0))    Inf else r$bf_h0),
      ha    = sapply(rows, function(r) if (is.na(r$bf_ha))    Inf else r$bf_ha),
      ratio = sapply(rows, function(r) if (is.na(r$bf_ratio)) Inf else r$bf_ratio),
      seq_len(n_pred)
    )
    desc <- !identical(input$de_sort_dir %||% "desc", "asc")
    ord <- if (sort_by == "pred") seq_len(n_pred) else order(sort_key, decreasing = desc)
    rows <- rows[ord]

    fmt_cell <- function(v) if (is.na(v) || !is.finite(v)) HTML("—") else fmt_html(v, digits = 4)

    tags$table(
      class = "de-bf-table",
      tags$thead(
        tags$tr(
          tags$th(""), tags$th("BF(H₀ vs UBM)"), tags$th(HTML("BF(H<sub>A</sub> vs UBM)")), tags$th(HTML("BF(H<sub>A</sub> vs H<sub>0</sub>)"))
        ),
        if (n_pred > 1)
          tags$tr(class = "de-joint-row",
            tags$td(tags$strong("Joint")),
            tags$td(fmt_cell(joint_h0)),
            tags$td(tags$strong(fmt_cell(joint_ha))),
            tags$td(fmt_cell(joint_rat))
          )
      ),
      tags$tbody(
        lapply(rows, function(r) {
          i <- r$idx
          if (!isTRUE(r$valid))
            tags$tr(tags$td(paste0("Pred. ", i)),
                    tags$td("—"), tags$td("—"), tags$td("—"))
          else
            tags$tr(tags$td(paste0("Pred. ", i)),
                    tags$td(fmt_cell(r$bf_h0)),
                    tags$td(fmt_cell(r$bf_ha)),
                    tags$td(fmt_cell(r$bf_ratio)))
        })
      )
    )
  })

  # ---- Save / Restore session ------------------------------------------------
  # Write a snapshot to a temp file on every state change. downloadHandler
  # just copies that file — avoids the reactive-context issues of reading
  # reactiveValues inside the content function.
  shinyjs::disable("save_session")
  session_dirty   <- reactiveVal(FALSE)
  snapshot_inited <- reactiveVal(FALSE)

  snapshot_path <- tempfile(fileext = ".rds")
  observe({
    n_c <- safe_num(n_cols_d(), 1L)
    n_r <- safe_num(n_rows_d(), 1L)
    req(is.finite(n_c) && n_c >= 1, is.finite(n_r) && n_r >= 1)
    if (isolate(render_blocked())) return()
    snap <- list()
    for (c in seq_len(n_c)) {
      for (sfx in c("_p_ctrl", "_p_exp", "_h1_ref", "_h1_relation")) {
        k <- paste0("col_", c, sfx)
        v <- stored[[k]]
        if (!is.null(v)) snap[[k]] <- v
      }
      # Data Analysis tab per-prediction inputs (Successes / N for both groups)
      # — dynamically rendered (recreated when n_cols changes) and read directly
      # from `input`, not `stored`, so capture their live values here instead.
      for (pfx in c("de_kc_", "de_ke_", "de_nc_", "de_nt_")) {
        k <- paste0(pfx, c)
        v <- input[[k]]
        if (!is.null(v)) snap[[k]] <- v
      }
    }
    for (r in seq_len(n_r)) {
      k <- paste0("N_", r)
      v <- stored[[k]]
      if (!is.null(v)) snap[[k]] <- v
    }
    state <- list(
      app_id  = "two_binom",
      version = "1",
      inputs  = list(
        n_rows              = input$n_rows,
        n_cols              = input$n_cols,
        alpha               = input$alpha,
        bf_threshold        = input$bf_threshold,
        h1_wiggle           = input$h1_wiggle,
        use_bonferroni      = input$use_bonferroni,
        conv_rule           = input$conv_rule,
        use_parallel        = input$use_parallel,
        pa_bf_type          = input$pa_bf_type,
        nf_bf_type          = input$nf_bf_type,
        w_tol_exp           = input$w_tol_exp,
        conv_h              = input$conv_h,
        quad_G              = input$quad_G,
        de_sort_by          = input$de_sort_by,
        de_sort_dir         = input$de_sort_dir,
        de_nc_global        = input$de_nc_global,
        de_nt_global        = input$de_nt_global,
        set_all_p_ctrl      = input$set_all_p_ctrl,
        set_all_p_exp       = input$set_all_p_exp,
        set_all_h1_relation = input$set_all_h1_relation,
        set_all_h1_ref      = input$set_all_h1_ref,
        nf_target           = input$nf_target,
        nf_max_n            = input$nf_max_n,
        main_tabs           = input$main_tabs,
        vi_xscale           = input$vi_xscale,
        vi_layout           = input$vi_layout,
        vi_k                = input$vi_k,
        vi_theta_c          = input$vi_theta_c,
        vi_theta_a          = input$vi_theta_a,
        vi_delta0           = input$vi_delta0,
        vi_m                = input$vi_m,
        vi_diff_v           = input$vi_diff_v,
        vi_n                = input$vi_n
      ),
      stored = snap
    )
    tryCatch(saveRDS(state, snapshot_path), error = function(e) NULL)
    if (!isolate(snapshot_inited())) {
      snapshot_inited(TRUE)
    } else if (!isolate(session_dirty())) {
      session_dirty(TRUE)
      shinyjs::enable("save_session")
    }
  })

  output$save_session <- downloadHandler(
    filename = function() {
      paste0("bf_power_two_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds")
    },
    content = function(file) {
      if (file.exists(snapshot_path)) file.copy(snapshot_path, file)
    }
  )

  restore_state <- function(state) {
    inp <- state$inputs

    # 1. Write stored values under sync_lock so cell sync observers don't fire
    #    and overwrite the restored values with stale UI defaults.
    sync_lock(TRUE)
    for (key in names(state$stored)) stored[[key]] <- state$stored[[key]]
    # de_nc_global/de_nt_global live in `inputs` (single scalars, not
    # per-prediction) but de_inputs_ui reads them from `stored` since that UI
    # block is rebuilt from scratch on restore — mirror them there too.
    if (!is.null(inp$de_nc_global)) stored[["de_nc_global"]] <- inp$de_nc_global
    if (!is.null(inp$de_nt_global)) stored[["de_nt_global"]] <- inp$de_nt_global
    sync_lock(FALSE)

    # 2. Update grid dimensions — triggers init_column_defaults which only fills NULLs
    if (!is.null(inp$n_cols)) updateNumericInput(session, "n_cols", value = inp$n_cols)
    if (!is.null(inp$n_rows)) updateNumericInput(session, "n_rows", value = inp$n_rows)

    # 3. Push restored stored values to cell inputs
    sync_lock(TRUE)
    sync_all_columns()
    sync_lock(FALSE)

    # 4. Sync all sidebar inputs (including set_all_* so sidebar fields match)
    if (!is.null(inp$alpha))               updateNumericInput(session,  "alpha",               value    = inp$alpha)
    if (!is.null(inp$bf_threshold))        updateNumericInput(session,  "bf_threshold",        value    = inp$bf_threshold)
    if (!is.null(inp$h1_wiggle))           updateNumericInput(session,  "h1_wiggle",           value    = inp$h1_wiggle)
    if (!is.null(inp$use_bonferroni))      updateCheckboxInput(session, "use_bonferroni",      value    = inp$use_bonferroni)
    if (!is.null(inp$conv_rule)) {
      if (!identical(inp$conv_rule, isolate(input$conv_rule))) skip_rule_tick(TRUE)
      updateRadioButtons(session, "conv_rule", selected = inp$conv_rule)
    }
    if (!is.null(inp$use_parallel))        updateCheckboxInput(session, "use_parallel",        value    = inp$use_parallel)
    if (!is.null(inp$pa_bf_type))          { pa_bf_type_rv(inp$pa_bf_type); updateRadioButtons(session, "pa_bf_type", selected = inp$pa_bf_type) }
    if (!is.null(inp$nf_bf_type))          { nf_bf_type_rv(inp$nf_bf_type); updateRadioButtons(session, "nf_bf_type", selected = inp$nf_bf_type) }
    if (!is.null(inp$w_tol_exp))           updateSelectInput(session,   "w_tol_exp",           selected = inp$w_tol_exp)
    if (!is.null(inp$conv_h))              updateSelectInput(session,   "conv_h",              selected = inp$conv_h)
    if (!is.null(inp$quad_G))              updateSelectInput(session,   "quad_G",              selected = inp$quad_G)
    if (!is.null(inp$de_sort_by))          updateRadioButtons(session,  "de_sort_by",          selected = inp$de_sort_by)
    if (!is.null(inp$de_sort_dir))         updateRadioButtons(session,  "de_sort_dir",         selected = inp$de_sort_dir)
    if (!is.null(inp$set_all_p_ctrl))      updateNumericInput(session,  "set_all_p_ctrl",      value    = inp$set_all_p_ctrl)
    if (!is.null(inp$set_all_p_exp))       updateNumericInput(session,  "set_all_p_exp",       value    = inp$set_all_p_exp)
    if (!is.null(inp$set_all_h1_relation)) updateSelectInput(session,   "set_all_h1_relation", selected = inp$set_all_h1_relation)
    if (!is.null(inp$set_all_h1_ref))      updateNumericInput(session,  "set_all_h1_ref",      value    = inp$set_all_h1_ref)
    if (!is.null(inp$nf_target))           updateNumericInput(session,  "nf_target",           value    = inp$nf_target)
    if (!is.null(inp$nf_max_n))            updateNumericInput(session,  "nf_max_n",            value    = inp$nf_max_n)

    # 5. Re-render N inputs with restored values
    restore_n_trigger(isolate(restore_n_trigger()) + 1L)

    # 6. Force full redraw
    invalidate_results()
    results_display_version(isolate(results_display_version()) + 1L)

    # violated-predictions page and the active tab
    if (!is.null(inp$vi_k)) updateNumericInput(session, "vi_k", value = suppressWarnings(as.numeric(inp$vi_k)))
    if (!is.null(inp$vi_theta_c)) updateNumericInput(session, "vi_theta_c", value = inp$vi_theta_c)
    if (!is.null(inp$vi_theta_a)) updateNumericInput(session, "vi_theta_a", value = inp$vi_theta_a)
    if (!is.null(inp$vi_delta0)) updateNumericInput(session, "vi_delta0", value = inp$vi_delta0)
    if (!is.null(inp$vi_m)) updateTextInput(session, "vi_m", value = as.character(inp$vi_m))
    if (!is.null(inp$vi_diff_v)) updateTextInput(session, "vi_diff_v", value = as.character(inp$vi_diff_v))
    if (!is.null(inp$vi_n)) updateTextInput(session, "vi_n", value = as.character(inp$vi_n))
    if (!is.null(inp$vi_xscale)) updateRadioButtons(session, "vi_xscale", selected = inp$vi_xscale)
    if (!is.null(inp$vi_layout)) updateRadioButtons(session, "vi_layout", selected = inp$vi_layout)
    if (!is.null(inp$main_tabs) && inp$main_tabs %in% share_tab_ids) bslib::nav_select("main_tabs", inp$main_tabs, session = session)
    if (identical(inp$main_tabs, "violations")) shinyjs::delay(2500, shinyjs::click("vi_run"))
  }

  observeEvent(input$restore_session, {
    req(input$restore_session)
    state <- tryCatch(readRDS(input$restore_session$datapath), error = function(e) NULL)
    if (is.null(state) || !identical(state$app_id, "two_binom")) return()
    restore_state(state)
  })

  # ── Share link + QR code ────────────────────────────────────────────
  # The whole input travels in the URL hash (#s=...): nothing is stored on the server.
  share_input_ids <- c("vi_xscale", "vi_layout", "n_rows", "n_cols", "alpha", "bf_threshold", "h1_wiggle", "use_bonferroni", "conv_rule", "use_parallel", "pa_bf_type", "nf_bf_type", "w_tol_exp", "conv_h", "quad_G", "de_sort_by", "de_sort_dir", "de_nc_global", "de_nt_global", "set_all_p_ctrl", "set_all_p_exp", "set_all_h1_relation", "set_all_h1_ref", "nf_target", "nf_max_n", "main_tabs", "vi_k", "vi_theta_c", "vi_theta_a", "vi_delta0", "vi_m", "vi_diff_v", "vi_n", "vi_k", "vi_theta_c", "vi_theta_a", "vi_delta0", "vi_m", "vi_diff_v", "vi_n", "main_tabs")
  share_tab_ids   <- c("hypotheses", "power_analysis", "sample_size", "violations", "data_analysis")
  share_or <- function(a, b) if (is.null(a) || length(a) == 0L || !nzchar(a)) b else a
  share_url <- function() {
    st <- tryCatch(readRDS(snapshot_path), error = function(e) NULL)
    if (is.null(st)) return(NULL)
    js <- jsonlite::toJSON(st, auto_unbox = TRUE, null = "null", na = "null", digits = NA)
    raw <- memCompress(charToRaw(as.character(js)), type = "gzip")
    tok <- chartr("+/", "-_", gsub("=+$", "", gsub("\\s", "", jsonlite::base64_enc(raw))))
    cd <- session$clientData; host <- share_or(cd$url_hostname, "")
    base <- if (host %in% c("", "localhost", "127.0.0.1")) "https://power-two-binom.decision-research.de/" else
      paste0(cd$url_protocol, "//", host, if (nzchar(share_or(cd$url_port, ""))) paste0(":", cd$url_port), cd$url_pathname)
    paste0(base, "#s=", tok)
  }
  share_qr_matrix <- function(url) {
    if (is.null(url) || !nzchar(url) || nchar(url) >= 2300 || !requireNamespace("qrcode", quietly = TRUE)) return(NULL)
    for (e in c("Q", "M", "L")) {
      m <- tryCatch(as.matrix(qrcode::qr_code(url, ecl = e)), error = function(err) NULL)
      if (!is.null(m)) return(m)
    }
    NULL
  }
  observeEvent(input$share_open, {
    url <- tryCatch(share_url(), error = function(e) NULL)
    if (is.null(url)) { showNotification("The share link could not be created.", type = "error"); session$sendCustomMessage("pw_qr", list(fail = TRUE)); return() }
    qr <- share_qr_matrix(url)
    svg <- NULL
    if (!is.null(qr)) {
      n <- nrow(qr); q <- 4; cells <- character()
      for (i in seq_len(n)) { r <- which(qr[i, ]); if (length(r)) cells <- c(cells, sprintf("M%d %dh1v1h-1z", r - 1 + q, i - 1 + q)) }
      svg <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" shape-rendering="crispEdges"><rect width="100%%" height="100%%" fill="#fff"/><path fill="#000" d="%s"/></svg>',
                     n + 2L * q, n + 2L * q, paste(cells, collapse = ""))
    }
    session$sendCustomMessage("pw_qr", list(svg = svg, url = url))
  })
  output$qr_pdf <- downloadHandler(
    filename = function() paste0("power-two-input-qr-", Sys.Date(), ".pdf"),
    content = function(file) {
      qr <- share_qr_matrix(isolate(share_url())); req(!is.null(qr))
      n <- nrow(qr); pad <- 4L; tot <- n + 2L * pad
      grDevices::pdf(file, width = 4, height = 4)
      graphics::par(mai = c(0, 0, 0, 0)); graphics::plot.new(); graphics::plot.window(c(0, tot), c(0, tot), xaxs = "i", yaxs = "i")
      idx <- which(qr, arr.ind = TRUE)
      graphics::rect(pad + idx[, 2] - 1, tot - pad - idx[, 1], pad + idx[, 2], tot - pad - idx[, 1] + 1, col = "black", border = NA)
      grDevices::dev.off()
    }, contentType = "application/pdf")
  outputOptions(output, "qr_pdf", suspendWhenHidden = FALSE)

  # keep only what a share link may set: known input ids and plain table cells (no code, no objects)
  share_sanitize <- function(x) {
    if (!is.list(x) || !identical(x$app_id, "two_binom")) return(NULL)
    scalar <- function(v) is.atomic(v) && length(v) == 1L && !is.na(v) && (!is.character(v) || nchar(v) <= 40)
    inp <- x$inputs[names(x$inputs) %in% share_input_ids]
    inp <- inp[vapply(inp, scalar, logical(1))]
    st <- x$stored
    st <- st[grepl("^(col_[0-9]+_[a-z0-9_]+|de_[a-z]+_[0-9]+|N_[0-9]+)$", names(st))]
    st <- st[vapply(st, scalar, logical(1))]
    list(app_id = "two_binom", version = "1", inputs = inp, stored = st)
  }
  observeEvent(input$share_payload, {
    tok <- as.character(input$share_payload)
    bad <- function() { showNotification("This share link is not valid (or was cut off).", type = "error", duration = 10); session$sendCustomMessage("pw_share_done", list()) }
    if (length(tok) != 1L || is.na(tok) || nchar(tok) > 20000 || !grepl("^[A-Za-z0-9_-]+$", tok)) { bad(); return() }
    tok <- chartr("-_", "+/", tok)
    tok <- paste0(tok, strrep("=", (4 - nchar(tok) %% 4) %% 4))
    state <- tryCatch({
      txt <- rawToChar(memDecompress(jsonlite::base64_dec(tok), type = "gzip"))
      if (nchar(txt, type = "bytes") > 2e5) stop("too large")
      share_sanitize(jsonlite::fromJSON(txt, simplifyVector = TRUE))
    }, error = function(e) NULL)
    if (is.null(state)) { bad(); return() }
    restore_state(state)
    session$sendCustomMessage("pw_share_done", list())
  })

  # ── Violated predictions ─────────────────────────────────────────────
  vi_res <- reactiveVal(NULL)
  vi_num_list <- function(x) {
    v <- suppressWarnings(as.numeric(trimws(strsplit(gsub(";", ",", x), ",")[[1]])))
    v[!is.na(v)]
  }

  observeEvent(input$vi_run, {
    ks <- suppressWarnings(as.integer(input$vi_k))
    ms <- unique(vi_num_list(input$vi_m)); dv <- unique(vi_num_list(input$vi_diff_v)); ns <- unique(vi_num_list(input$vi_n))
    th_c <- input$vi_theta_c; th_a <- input$vi_theta_a; d0 <- input$vi_delta0
    err <- function(msg) { showNotification(msg, type = "error", duration = 8); NULL }
    if (length(ks) != 1 || is.na(ks) || ks < 2 || ks > 60)
      return(err("Predictions k: one whole number between 2 and 60."))
    if (length(ms) == 0 || any(ms != round(ms)) || any(ms < 0) || length(ms) > 8 || all(ms > max(ks)))
      return(err("Violated predictions (m): up to eight whole numbers, each at most k."))
    if (is.na(th_c) || is.na(th_a) || is.na(d0) || th_c <= 0 || th_c >= 1 || th_a <= 0 || th_a >= 1 || d0 <= -1 || d0 >= 1)
      return(err("Check θ_c, θ_t and the cutoff δ₀."))
    if (th_a - th_c <= d0) return(err("The correct predictions need θ_t − θ_c above the cutoff δ₀."))
    if (any(ms > 0) && (length(dv) == 0 || any(dv > d0) || any(th_c + dv <= 0 | th_c + dv >= 1) || length(dv) > 8))
      return(err("Differences of the violated predictions: up to eight values that are not above the cutoff δ₀ and keep θ_t between 0 and 1."))
    if (length(ns) == 0 || any(ns != round(ns)) || any(ns < 1 | ns > 2000) || length(ns) > 10)
      return(err("Sample sizes: up to ten whole numbers between 1 and 2000."))
    n_sc <- sum(vapply(ks, function(k) sum(ifelse(ms[ms <= k] == 0, 1, length(dv))), numeric(1))) * length(ns)
    if (n_sc > 100) return(err(sprintf("%d scenarios are too many (maximum 100).", n_sc)))
    qg <- if (identical(input$quad_G, "auto") || is.null(input$quad_G)) NULL else as.integer(input$quad_G)
    set <- list(theta_c = th_c, theta_a = th_a, delta0 = d0, tau = input$bf_threshold, alpha = input$alpha,
                rule = input$conv_rule, bonferroni = isTRUE(input$use_bonferroni), eps = input$h1_wiggle,
                h = safe_num(suppressWarnings(as.numeric(input$conv_h)), 0.01),
                w_tol = 10 ^ safe_num(suppressWarnings(as.numeric(input$w_tol_exp)), -12), G = qg)
    res <- local({
      run_violation_grid(ms = sort(ms), diffs_v = dv, ns = sort(ns), ks = ks, theta_c = th_c, theta_a = th_a,
                                delta0 = d0, eps = set$eps, alpha = set$alpha, bonferroni = set$bonferroni,
                                rule = set$rule, tau = set$tau, h = set$h, w_tol = set$w_tol, G = set$G,
                                progress = NULL)
    })
    res$set <- set
    vi_res(res)
  })

  output$vi_summary <- renderUI({
    ms <- unique(vi_num_list(input$vi_m)); tv <- unique(vi_num_list(input$vi_diff_v)); ns <- unique(vi_num_list(input$vi_n))
    if (length(ms) == 0 || length(ns) == 0 || (any(ms > 0) && length(tv) == 0))
      return(div(class = "vi-help", style = "color:#92400e;", "Enter at least one value in each of the three fields."))
    ks <- suppressWarnings(as.integer(input$vi_k))
    if (length(ks) != 1 || is.na(ks)) return(div(class = "vi-help", style = "color:#92400e;", "Enter at least one value in each of the three fields."))
    n_sc <- sum(vapply(ks, function(k) sum(ifelse(ms[ms <= k] == 0, 1, length(tv))), numeric(1))) * length(ns)
    div(class = "vi-help", sprintf("%d value%s of m \u00d7 %d value%s of \u0394 \u00d7 %d sample size%s = <b>%d scenarios</b> (k = %s)%s",
                                   length(ms), if (length(ms) == 1) "" else "s", length(tv), if (length(tv) == 1) "" else "s", length(ns), if (length(ns) == 1) "" else "s",
                                   n_sc, paste(ks, collapse = ", "), if (any(ms == 0) && length(tv) > 1) "; m = 0 needs no violated value" else "") |> HTML())
  })

  vi_fig <- reactive({
    res <- vi_res(); req(res)
    make_violation_plot(res, show = "disagree", tau = res$set$tau,
                         x_scale = input$vi_xscale %||% "same", layout = input$vi_layout %||% "blocks")
  })

  output$vi_has <- reactive(!is.null(vi_res()))
  outputOptions(output, "vi_has", suspendWhenHidden = FALSE)
  output$vi_multi <- reactive(!is.null(vi_res()) && length(unique(vi_res()$rows$m)) > 1L)
  outputOptions(output, "vi_multi", suspendWhenHidden = FALSE)

  output$vi_plotly <- renderPlotly({
    res <- vi_res(); req(res)
    make_violation_plotly(res, tau = res$set$tau, x_scale = input$vi_xscale %||% "same", layout = input$vi_layout %||% "blocks")
  })

  output$vi_note <- renderUI({
    res <- vi_res()
    if (is.null(res)) return(NULL)
    s <- res$set
    div(class = "vi-help", style = "margin:2px 0 6px;",
        HTML(sprintf("Test: %s (&alpha; = %s%s). BF decision: BF &gt; &tau; = %s. <b>Disagreement</b>: the Bayes factor and the test decide differently. Dashed line: BF = &tau;. Axis compressed; marks show actual values.",
                     if (identical(s$rule, "any")) "at least one significant" else "all significant", format(s$alpha),
                     if (s$bonferroni) ", Bonferroni" else "", format(s$tau))))
  })

  vi_table <- reactive({
    res <- vi_res(); req(res)
    r <- res$rows
    data.frame(`Violated (m)` = r$m, `True difference of violated` = ifelse(is.na(r$theta_v), "-", formatC(r$theta_v, format = "f", digits = 2)),
               N = r$n, `Median log10 BF` = round(r$median_log10, 2),
               `P(BF > tau)` = signif(r$p_bf, 3), `P(test significant)` = signif(r$p_test, 3),
               `P(agreement)` = signif(r$agree, 3), `P(disagreement)` = signif(r$disagree, 3), check.names = FALSE)
  })
  output$vi_table <- renderTable({ vi_table() }, digits = 4, striped = TRUE, spacing = "xs")
  output$vi_table_ui <- renderUI({
    req(vi_res())
    tags$details(style = "margin-top:10px;", tags$summary("Numbers"), div(style = "overflow-x:auto; font-size:12px;", tableOutput("vi_table")))
  })

  output$vi_dl_pdf <- downloadHandler(
    filename = function() "violated_predictions.pdf",
    content = function(file) {
      res <- vi_res(); req(res)
      if (identical(input$vi_layout, "one") && length(unique(res$rows$m)) > 1L) {
        # "All in one plot" on screen: save that figure too, not the panels per m
        g <- vi_fig()
        ggplot2::ggsave(file, g$plot, device = grDevices::cairo_pdf, width = 10, height = max(5, g$height_in), limitsize = FALSE)
      } else {
        pp_pdf(res, res$set$tau, file, strength_lab = expression(paste("True difference ", (theta[t] - theta[c]), " of the violated predictions")))
      }
    })
  output$vi_dl_csv <- downloadHandler(
    filename = function() "violated_predictions.csv",
    content = function(file) utils::write.csv(vi_table(), file, row.names = FALSE))

}

shinyApp(ui, server)