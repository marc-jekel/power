#' Plot how the evidence accumulates across predictions
#'
#' Draws the result of [analyze_counts()]. The upper panel shows the Bayes
#' factor of each prediction on its own, the lower panel the running product:
#' the joint Bayes factor of predictions 1 to `i`. A few large Bayes factors
#' can carry predictions that look unconvincing on their own, whereas one very
#' small Bayes factor drags the whole product down (the last point is the joint
#' Bayes factor in the table's `"joint"` row).
#'
#' @param x A `manypred_counts` object from [analyze_counts()].
#' @param which Which comparison to show: `"ha_ubm"` (default, `jH_A` vs `UBM`),
#'   `"h0_ubm"` (`jH_0` vs `UBM`) or `"ha_h0"` (`jH_A` vs `jH_0`).
#' @param tau Threshold marked in the lower panel (default 10).
#' @param ... Not used.
#' @return A `ggplot` object. Needs the ggplot2 and ggtext packages.
#' @examples
#' \donttest{
#' g <- analyze_counts(x = c(13, 11, 12, 6, 14), n = 17)
#' plot(g)
#' }
#' @export
plot.manypred_counts <- function(x, which = c("ha_ubm", "h0_ubm", "ha_h0"), tau = 10, ...) {
  need_ggplot2()
  which <- match.arg(which)
  check_scalar(tau, "tau", lower = 0, upper = Inf)
  col <- switch(which, ha_ubm = "bf_ha", h0_ubm = "bf_h0", ha_h0 = "bf_ratio")
  if (!all(c("prediction", col) %in% names(x))) {
    stop("`x` must be the result of analyze_counts().", call. = FALSE)
  }
  body <- as.data.frame(x)
  body <- body[body$prediction != "joint", , drop = FALSE]
  bf <- body[[col]]
  lg <- function(v) log10(pmax(v, 1e-300))
  idx <- seq_along(bf)
  single <- data.frame(i = idx, value = lg(bf), up = bf >= 1,
                       panel = "Each prediction on its own", stringsAsFactors = FALSE)
  running <- data.frame(i = idx, value = lg(cumprod(bf)),
                        panel = "Product of predictions 1 to i (joint Bayes factor so far)",
                        stringsAsFactors = FALSE)
  d_bar <- single
  d_line <- running
  lev <- c(single$panel[1L], running$panel[1L])
  d_bar$panel <- factor(d_bar$panel, levels = lev)
  d_line$panel <- factor(d_line$panel, levels = lev)
  last <- d_line[nrow(d_line), , drop = FALSE]
  final_lab <- paste0("joint BF = ", format_bf(10^last$value))
  hlines <- data.frame(panel = factor(c(lev[1L], lev[2L], lev[2L]), levels = lev),
                       y = c(0, 0, log10(tau)),
                       type = c("solid", "solid", "dashed"), stringsAsFactors = FALSE)

  ggplot2::ggplot() +
    ggplot2::geom_hline(data = hlines, ggplot2::aes(yintercept = y, linetype = type),
                        colour = "#64748b", linewidth = 0.4, show.legend = FALSE) +
    ggplot2::scale_linetype_manual(values = c(solid = "solid", dashed = "dashed")) +
    ggplot2::geom_col(data = d_bar, ggplot2::aes(x = i, y = value, fill = up),
                      width = 0.7, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#0f766e", `FALSE` = "#b45309")) +
    (if (nrow(d_line) > 1L) ggplot2::geom_line(data = d_line, ggplot2::aes(x = i, y = value),
                                              colour = "#1d4ed8", linewidth = 0.8)) +
    ggplot2::geom_point(data = d_line, ggplot2::aes(x = i, y = value),
                        colour = "#1d4ed8", size = 1.8) +
    ggplot2::geom_text(data = last, ggplot2::aes(x = i, y = value, label = final_lab),
                       hjust = 1, vjust = -0.9, size = 3.4, colour = "#1d4ed8",
                       fontface = "bold") +
    ggplot2::facet_wrap(ggplot2::vars(panel), ncol = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = function(lims) unique(round(pretty(lims)))) +
    ggplot2::scale_y_continuous(breaks = whole_powers, labels = log10_labels,
                                expand = ggplot2::expansion(mult = c(0.08, 0.2))) +
    ggplot2::labs(x = "Prediction", y = "Bayes factor") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(hjust = 0, face = "bold"))
}

# Whole powers of ten as axis breaks, thinned to at most six.
whole_powers <- function(lims) {
  b <- seq(ceiling(lims[1L]), floor(lims[2L]))
  if (length(b) > 6L) b <- unique(b[round(seq(1, length(b), length.out = 6))])
  b
}

# Axis labels for log10 values: 10^v, with 1 for v = 0 (plotmath, one style).
log10_labels <- function(v) {
  lab <- ifelse(v == 0, "1", paste0("10^", v))
  parse(text = lab)
}

# A Bayes factor as short text: plain below 1000, 10^e notation above.
format_bf <- function(v) {
  if (!is.finite(v)) return("NA")
  if (v >= 1e4) return(sprintf("%.1fe%d", v / 10^floor(log10(v)), floor(log10(v))))
  if (v >= 100) return(format(round(v), big.mark = ","))
  if (v >= 1e-2) return(format(signif(v, 2)))
  sprintf("%.1e", v)
}

globalVariables(c("i", "up", "panel", "type"))
