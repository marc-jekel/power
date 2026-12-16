# Figures of the article (loaded with source("_paper_figures.R")). The drawing code is that of the two apps,
# with which the figures were made; the numbers come from the package manypred.
# Created from app_one_binom.r / app_two_binom.r: change the apps first, then this file.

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
pp_nice_step <- function(lim) { steps <- c(1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000); steps[which(diff(lim) / steps <= 8)[1]] }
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
  centre <- if (length(tv) > 1) (tv - min(tv)) / min(diff(tv)) * step else rep(0, max(1, length(vals)))   # groups spaced by their value, as in the article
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
       xlab = bquote(paste("BF(", jH[A], " vs. UBM), ", .(k), " joint predictions")), ylab = "")
  pp_axis(xlim, ax, log10_thr)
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
  mtext("Sample size per condition (N)", side = 2, line = 2.9, cex = par("cex")); box()
  par(mar = c(4.2, 0.6, 1.6, 4.5))
  plot(NA, xlim = c(-0.12, 1.12), ylim = y_lim, xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i", xlab = "", ylab = "")
  mtext("P(disagreement)", side = 1, line = par("mgp")[1], cex = par("cex"), xpd = NA)
  abline(v = c(0, 0.5, 1), col = "#EEF2F6"); axis(1, at = c(0, 0.5, 1), labels = c("0", ".5", "1"), gap.axis = -1)
  for (key in unique(vkey)) { kk <- which(vkey == key); kk <- kk[order(y_row[kk])]; lines(d$bf_only[kk], y_row[kk], col = col_line, lwd = 1) }
  points(d$bf_only, y_row, pch = 19, col = cols, cex = 1.1); box()
  axis(4, at = centre, labels = if (has_none && !length(tv)) "none" else formatC(tv, format = "f", digits = 2), las = 1)
  mtext(strength_lab, side = 4, line = 3.2, las = 1, cex = par("cex"))
  invisible(ax$brk)
}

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
  too_close  <- function(b) any(abs(b - extra_brks) < 1.1)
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
    ggplot2::coord_flip(xlim = c(-0.70, 0.35), ylim = c(y_lo, y_hi), clip = "off") +
    ggplot2::annotate("richtext", y = brks[brks >= y_lo - 0.04 * (y_hi - y_lo) & brks <= y_hi + 0.04 * (y_hi - y_lo)], x = -0.80,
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
      axis.title.x       = ggplot2::element_text(margin = ggplot2::margin(t = 16), size = 10, color = "#334155"),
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
    p <- p + ggplot2::annotate("richtext", y = lbl_y, x = -0.36,
                               label = pct_above, hjust = lbl_hjust, fill = grDevices::adjustcolor("white", 0.9), label.color = NA, label.padding = grid::unit(2, "pt"), size = 3.1,
                               color = "#0b5c55", fontface = "italic")
  if (!is.na(pct_below))
    p <- p + ggplot2::annotate("richtext", y = lbl_y, x = -0.48,
                               label = pct_below, hjust = lbl_hjust, fill = grDevices::adjustcolor("white", 0.9), label.color = NA, label.padding = grid::unit(2, "pt"), size = 3.1,
                               color = "#78350f", fontface = "italic")
  p
}

# Figures 2, 3 and 5: conventional power (dashed) and Bayes factor power (solid) against the number of predictions.
# g: result of power_grid() for k = 1, ..., K.
paper_curves <- function(g, file, two_group = FALSE) {
  pal <- if (two_group) c("#0b5c55", "#334155", "#b45309", "#7c3aed", "#be123c") else c("#0b5c55", "#c2410c", "#1d4ed8", "#a16207")
  ns <- sort(unique(g$n)); ks <- sort(unique(g$k))
  grDevices::cairo_pdf(file, width = 10, height = 6.5); on.exit(grDevices::dev.off())
  par(mar = c(5, 5.5, 4, 15), las = 0, family = "sans", cex = 1.2)
  plot(NULL, xlim = range(ks), ylim = c(0, 1), xlab = "Number of predictions (k)", ylab = "Power", main = "", xaxt = "n")
  axis(1, at = ks)
  abline(h = c(0.2, 0.5, 0.8), col = "#e3e9f2", lty = 3)
  for (i in seq_along(ns)) {
    d <- g[g$n == ns[i], ]; d <- d[order(d$k), ]; col <- pal[i]
    lines(d$k, d$bf_power_ubm, lwd = 2, col = col); points(d$k, d$bf_power_ubm, pch = 19, cex = 0.85, col = col)
    lines(d$k, d$power, lwd = 2, lty = 2, col = col); points(d$k, d$power, pch = 23, cex = 0.85, col = col, bg = "white")
  }
  x_leg <- grconvertX(par("plt")[2] + 0.015, from = "nfc", to = "user")
  legend(x_leg, grconvertY(par("plt")[4], from = "nfc", to = "user"), xpd = TRUE, bty = "n", lwd = 2, pch = 19, col = pal[seq_along(ns)],
         legend = paste0("N=", ns), title = if (two_group) "Sample size per group\nper prediction" else "Sample size per prediction")
  legend(x_leg, grconvertY(par("plt")[3], from = "nfc", to = "user"), xpd = TRUE, bty = "n", lwd = 2, lty = c(2, 1), pch = c(23, 19),
         pt.bg = c("white", NA), legend = c("Conventional power", "Bayes factor power"), col = "grey30", yjust = 0)
}

# Figure 4: distribution of the three joint Bayes factors. d: result of bf_distribution().
paper_distribution <- function(d, file) {
  s <- d$summary; lt <- log10(d$tau)
  p1 <- make_gg_violin(d$log10_h0, "H0", "#cbd5e1", "#475569", lt, exact_median_log10 = s$median_log10_h0)
  p2 <- make_gg_violin(d$log10_ha, "HA", "#ccfbf1", "#0f766e", lt, exact_pct_above = s$prop_above_ubm, exact_median_log10 = s$median_log10_ha)
  p3 <- make_gg_violin(d$log10_ratio, "ratio", "#fef3c7", "#b45309", lt, exact_pct_above = s$prop_above_h0, exact_median_log10 = s$median_log10_ratio)
  tg <- function(p) p + ggplot2::theme(plot.margin = ggplot2::margin(4, 8, 2, 4))
  comb <- patchwork::wrap_plots(tg(p1), tg(p2), tg(p3), design = "AABB\n#CC#") +
    patchwork::plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    ggplot2::theme(plot.title = ggplot2::element_blank(), plot.tag = ggplot2::element_text(size = 13, face = "bold"),
                   plot.tag.position = c(0.02, 0.98))
  ggplot2::ggsave(file, comb, width = 6.5, height = 4.5, device = grDevices::cairo_pdf)
}

# Figure 6 and the figures of the appendix. v: result of violated_predictions() for one value of m.
paper_violations <- function(v, file, tau = 10, height = 7.5) {
  grDevices::cairo_pdf(file, width = 10, height = height); on.exit(grDevices::dev.off())
  dens <- attr(v, "dens")
  pp_draw(as.data.frame(v), dens, v$k[1], v$m[1], tau, strength_lab = expression(theta[0]))
}
