#' Plot a power grid
#'
#' Draws the results of [power_grid()] as in the app: either power curves over
#' the number of predictions, one colour per sample size (solid: Bayes factor
#' power, dashed: conventional power), or a heatmap of one power measure over
#' sample size and number of predictions.
#'
#' For smooth curves compute the grid over consecutive values of `k`, for
#' example `power_grid(n = c(5, 10, 20), k = 1:50)`.
#'
#' @param x A `manypred_grid` object from [power_grid()].
#' @param type `"curves"` (default) or `"heatmap"`.
#' @param metric Which power to show: `"bf_power_ubm"` (default, Bayes factor
#'   power for `jH_A` vs `UBM`), `"bf_power_h0"` (`jH_A` vs `jH_0`) or `"power"`
#'   (conventional). In the curves, conventional power is always shown as well,
#'   and `metric = "power"` shows only that.
#' @param ... Not used.
#' @return A `ggplot` object. Needs the ggplot2 package.
#' @examples
#' \donttest{
#' g <- power_grid(n = c(5, 10, 20), k = 1:12)
#' plot(g)
#' plot(g, type = "heatmap")
#' }
#' @export
plot.manypred_grid <- function(x, type = c("curves", "heatmap"),
                               metric = c("bf_power_ubm", "bf_power_h0", "power"), ...) {
  need_ggplot2()
  type <- match.arg(type)
  metric <- match.arg(metric)
  if (!"power" %in% names(x) || !all(c("n", "k") %in% names(x))) {
    stop("`x` must be the result of power_grid().", call. = FALSE)
  }
  if (metric != "power" && !metric %in% names(x)) {
    stop(sprintf("`%s` is not in `x`; compute the grid with `bf = TRUE`.", metric),
         call. = FALSE)
  }
  x <- as.data.frame(x)
  x$n_f <- factor(x$n, levels = sort(unique(x$n)))
  bf_label <- if (metric == "bf_power_h0") "Bayes factor power (vs jH0)" else "Bayes factor power"

  if (type == "heatmap") {
    return(plot_grid_heatmap(x, metric, bf_label))
  }

  d <- data.frame(n_f = x$n_f, k = x$k, value = x$power, series = "Conventional power",
                  stringsAsFactors = FALSE)
  if (metric != "power") {
    d <- rbind(data.frame(n_f = x$n_f, k = x$k, value = x[[metric]], series = bf_label,
                          stringsAsFactors = FALSE), d)
  }
  d$series <- factor(d$series, levels = unique(d$series))
  series_names <- levels(d$series)
  shapes <- stats::setNames(c(19, 23)[seq_along(series_names)], series_names)
  lines <- stats::setNames(c("solid", "dashed")[seq_along(series_names)], series_names)
  if (length(series_names) == 1L) {           # conventional power only
    shapes[] <- 23; lines[] <- "dashed"
  }
  pal <- grid_palette(nlevels(x$n_f))

  ggplot2::ggplot(d, ggplot2::aes(x = k, y = value, colour = n_f,
                                  linetype = series, shape = series,
                                  group = interaction(n_f, series))) +
    ggplot2::geom_hline(yintercept = c(0.2, 0.5, 0.8), colour = "#e3e9f2", linetype = "dotted") +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 2.2, fill = "white") +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::scale_shape_manual(values = shapes) +
    ggplot2::scale_linetype_manual(values = lines) +
    ggplot2::scale_x_continuous(breaks = function(lims) unique(round(pretty(lims)))) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Number of predictions (k)", y = "Power",
                  colour = "Sample size per prediction", linetype = NULL, shape = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "right")
}

plot_grid_heatmap <- function(x, metric, bf_label) {
  fill_label <- switch(metric, power = "Conventional power", bf_power_ubm = "Bayes factor power",
                       bf_power_h0 = "Bayes factor power (vs jH0)")
  k_levels <- sort(unique(x$k))
  x$k_f <- factor(x$k, levels = k_levels)
  x$fill_value <- x[[metric]]
  # Thin the k labels when there are many (as the app's interactive heatmap
  # does, capping at 15 ticks), so labels never overlap.
  k_breaks <- thin_breaks(k_levels, max_breaks = 15L)
  ggplot2::ggplot(x, ggplot2::aes(x = k_f, y = n_f, fill = fill_value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::scale_x_discrete(breaks = as.character(k_breaks)) +
    ggplot2::scale_fill_gradientn(colours = c("#dc2626", "#facc15", "#22c55e"),
                                  limits = c(0, 1), name = fill_label,
                                  labels = function(v) paste0(round(v * 100), "%")) +
    ggplot2::labs(x = "Number of predictions (k)", y = "Sample size per prediction") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

# Evenly-spaced subset of at most `max_breaks` values from `levels`, always
# including the first and last.
thin_breaks <- function(levels, max_breaks) {
  n <- length(levels)
  if (n <= max_breaks) return(levels)
  idx <- unique(round(seq(1, n, length.out = max_breaks)))
  levels[idx]
}

# The app's series colours, recycled.
grid_palette <- function(n) {
  pal <- c("#0f766e", "#c2410c", "#1d4ed8", "#a16207", "#7c3aed",
           "#0e7490", "#be123c", "#4d7c0f", "#a21caf", "#374151")
  pal[((seq_len(n) - 1L) %% length(pal)) + 1L]
}

# Column names used inside ggplot2::aes(); ggplot2 is only suggested, so the
# .data pronoun is not imported.
globalVariables(c("k", "value", "n_f", "series", "k_f", "fill_value", "x", "y"))
