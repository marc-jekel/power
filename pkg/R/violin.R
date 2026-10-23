# Violin + box plot of a log10 Bayes factor distribution. Lifted from
# app_one_binom.r (identical in app_two). One change: the title is plain text,
# since the app's HTML title needed the ggtext package.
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
  # Use med_log directly for ceiling/floor to avoid floating-point drift from 10^x -> log10(x)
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
                 paste0(round(mean(vals <= log_thr_neg, na.rm = TRUE) * 100, 1), "% below 1/", k_label)
               else NA_character_
  thr_neg_in_range <- is.finite(log_thr_neg) && log_thr_neg > y_lo && log_thr_neg < y_hi
  thr_in_range     <- is.finite(log_thr)     && log_thr     > y_lo && log_thr     < y_hi
  show_zero        <- 0 >= y_lo && 0 <= y_hi
  extra_brks <- c(if (show_zero) 0 else NULL, if (thr_in_range) log_thr else NULL,
                  if (thr_neg_in_range) log_thr_neg else NULL)
  extra_lbls <- c(if (show_zero) "1" else NULL, if (thr_in_range) k_label else NULL,
                  if (thr_neg_in_range) paste0("1/", k_label) else NULL)
  too_close  <- function(b) any(abs(b - extra_brks) < 0.4)
  clean_base <- base_brks[!sapply(base_brks, too_close)]
  brks <- sort(c(clean_base, extra_brks))
  lbls <- ifelse(brks %in% extra_brks, extra_lbls[match(brks, extra_brks)], bf_lbl(brks))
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
    ggplot2::annotate(ggtext::GeomRichtext, y = med_log, x = -0.19, label = paste0("<b>", med_label, "</b>"), fill = NA, label.color = NA, label.padding = grid::unit(0, "pt"),
                      size = 2.9, color = line_col, fontface = "bold", hjust = 0.5) +
    ggplot2::coord_flip(xlim = c(-0.35, 0.35), ylim = c(y_lo, y_hi), clip = "off") +
    ggplot2::annotate(ggtext::GeomRichtext, y = brks[brks >= y_lo - 0.04 * (y_hi - y_lo) & brks <= y_hi + 0.04 * (y_hi - y_lo)], x = -0.47,
                      label = lbls[brks >= y_lo - 0.04 * (y_hi - y_lo) & brks <= y_hi + 0.04 * (y_hi - y_lo)],
                      fill = NA, label.color = NA, label.padding = grid::unit(0, "pt"), size = 3.2, color = "#4d4d4d") +
    ggplot2::scale_y_continuous(name = "Bayes factor", breaks = brks, labels = lbls) +
    ggplot2::labs(x = NULL, title = html_title) +
    ggplot2::theme_minimal(base_size = 11.5) +
    ggplot2::theme(
      plot.title         = ggplot2::element_text(hjust = 0.5, face = "bold", size = 12,
                                                    margin = ggplot2::margin(b = 4)),
      axis.text.y        = ggplot2::element_blank(),
      axis.ticks.y       = ggplot2::element_blank(),
      axis.text.x        = ggplot2::element_blank(),
      axis.title.x       = ggplot2::element_text(margin = ggplot2::margin(t = 30), size = 10, color = "#4d607a"),
      panel.grid.major.x = ggplot2::element_line(color = "#e2e8f0", linewidth = 0.4),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      plot.margin        = ggplot2::margin(8, 16, 8, 16)
    )
  if (show_zero)
    p <- p + ggplot2::geom_hline(yintercept = 0, color = "#94a3b8", linewidth = 0.6)
  if (thr_in_range)
    p <- p + ggplot2::geom_hline(yintercept = log_thr, linetype = "dashed",
                                 color = "#0f766e", linewidth = 1.0)
  if (thr_neg_in_range)
    p <- p + ggplot2::geom_hline(yintercept = log_thr_neg, linetype = "dashed",
                                 color = "#b45309", linewidth = 1.0)
  mid_y        <- (y_lo + y_hi) / 2
  thr_on_right <- (thr_in_range && log_thr > mid_y) || (thr_neg_in_range && log_thr_neg > mid_y)
  lbl_y        <- if (thr_on_right) y_lo else y_hi
  lbl_hjust    <- if (thr_on_right) 0    else 1
  if (!is.na(pct_above))
    p <- p + ggplot2::annotate("text", y = lbl_y, x = 0.32, label = pct_above,
                               hjust = lbl_hjust, size = 3.1, color = "#0f766e", fontface = "italic")
  if (!is.na(pct_below))
    p <- p + ggplot2::annotate("text", y = lbl_y, x = 0.20, label = pct_below,
                               hjust = lbl_hjust, size = 3.1, color = "#b45309", fontface = "italic")
  p
}
