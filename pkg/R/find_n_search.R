# Minimum-N search, lifted from the N-finder of the apps (identical in both).
# Two changes: `target` is now an argument (the apps read it from the enclosing
# scope), and nf_stabilize() no longer prints a message; find_n() reports the
# adjustment in its `adjusted` column instead.

# Search helper: multi-round parallel bisection.
# Each round evaluates n_cores interior points in parallel, narrowing the bracket
# by a factor of ~n_cores per round -> converges in log_{n_cores}(max_n) parallel
# rounds instead of log_2(max_n) sequential steps. With n_cores=1 falls back to
# plain binary search.
# par_map: optional function(pts) -> list of scalar values (same shape as mclapply output).
# When provided, used instead of mclapply in the parallel branch so Windows socket
# workers can be used (closures can't be exported to socket workers; par_map bundles
# pure compute_row_from_params calls instead).
nf_search <- function(eval_fn, max_n, n_cores, target, par_map = NULL, scan_first = FALSE) {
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

# Stability check: binomial power can oscillate (zig-zag) with n due to discreteness.
# After finding a candidate n, verify power stays >= target for 10 consecutive additional
# observations. If it dips, advance past the dip and recheck (Kelter & Pawel, 2025).
# Returns list(n = <final n>, adjusted = <TRUE if candidate was bumped up>).
nf_stabilize <- function(n_candidate, eval_fn, max_n, target) {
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
  list(n = n, adjusted = adjusted)
}
