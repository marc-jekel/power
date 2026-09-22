# Exact joint distributions by FFT convolution of per-prediction log-BF
# distributions. Identical in both apps; lifted verbatim.

# Cumulative convolution of per-prediction log-BF distributions.
# `values` / `weights` are lists (one entry per prediction) of the valid atoms
# of one quantity (e.g. log BF Ha), already restricted to finite values.
# Returns, for each c = 1..K, the distribution of the sum over predictions 1..c
# as list(off, pmf, h): value of bin i is (off + i - 1) * h.
# Linear convolution via FFT, padded to a 5-smooth length so the transform
# stays fast (stats::convolve pads to nx+ny-1, which can land on a large prime
# and make the FFT pathologically slow for wide grids).
fft_convolve <- function(a, b) {
  n  <- length(a) + length(b) - 1L
  nf <- nextn(n, c(2L, 3L, 5L))
  r  <- Re(fft(fft(c(a, numeric(nf - length(a)))) *
              fft(c(b, numeric(nf - length(b)))), inverse = TRUE)) / nf
  r[seq_len(n)]
}

bf_conv_cumulative <- function(values, weights, h = 0.01) {
  K <- length(values)
  out <- vector("list", K)

  to_dense <- function(v, wt) {
    if (length(v) == 0) return(list(off = 0L, pmf = 1))  # degenerate: mass at 0
    # Drop negligible-probability atoms: extreme binomial counts carry tiny
    # weight but huge |log BF|, which would needlessly bloat the grid. Their
    # mass is < ~1e-12 so prop/median are unaffected (means use the full set).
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
        # FFT-based convolution can introduce tiny negative round-off; clamp.
        pmf = pmax(fft_convolve(cur$pmf, nxt$pmf), 0)
      )
      out[[c]] <- list(off = cur$off, pmf = cur$pmf, h = h)
    }
  }
  out
}

# Helpers to read summaries off a convolved distribution.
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
# Display draws from a convolved distribution (for the violin/box plot only).
conv_sample <- function(d, n_draw) {
  pmf <- pmax(d$pmf, 0)
  if (n_draw <= 0 || sum(pmf) <= 0) return(numeric(0))
  idx <- sample.int(length(pmf), size = n_draw, replace = TRUE, prob = pmf / sum(pmf))
  (d$off + idx - 1L) * d$h + runif(n_draw, -d$h / 2, d$h / 2)
}
