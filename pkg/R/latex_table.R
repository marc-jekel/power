#' LaTeX table of a power grid
#'
#' Formats the results of [power_grid()] as a `booktabs` table in the style of
#' the app's APA table export: one row per sample size and, for each chosen
#' number of predictions, the Bayes factor power, the conventional power and
#' the median Bayes factor. The function only returns LaTeX text; it does not
#' run LaTeX. The table needs the `booktabs`, `threeparttable` (option `flushleft`), and `amsmath` packages.
#'
#' @param x A `manypred_grid` object from [power_grid()].
#' @param k The numbers of predictions to show as column groups. By default all
#'   of them if there are at most three, otherwise the smallest, the one closest
#'   to half of the largest, and the largest.
#' @param columns Which measures to show within each group, from `"bf_power"`
#'   (`jH_A` vs `UBM`), `"power"` (conventional) and `"median_bf"`
#'   (`jH_A` vs `UBM`).
#' @param caption Table caption (LaTeX).
#' @param label Optional LaTeX label.
#' @param standalone If `TRUE`, wrap the table in a complete `article` document.
#'
#' @return A character string of class `manypred_latex`; use `cat()` or print it
#'   to see the LaTeX.
#'
#' @examples
#' g <- power_grid(n = c(5, 10), k = c(1, 3, 6))
#' latex_table(g)
#' @export
latex_table <- function(x, k = NULL, columns = c("bf_power", "power", "median_bf"),
                        caption = "Power Analysis Results", label = NULL,
                        standalone = FALSE) {
  if (!inherits(x, "manypred_grid")) stop("`x` must be the result of power_grid().", call. = FALSE)
  columns <- match.arg(columns, several.ok = TRUE)
  source_col <- c(bf_power = "bf_power_ubm", power = "power", median_bf = "median_bf_ha")
  need <- source_col[columns]
  if (!all(need %in% names(x))) {
    stop("`x` has no Bayes factor results; compute it with `bf = TRUE` or use `columns = \"power\"`.",
         call. = FALSE)
  }
  ks <- sort(unique(x$k))
  if (is.null(k)) {
    k <- if (length(ks) <= 3L) ks else unique(c(min(ks), ks[which.min(abs(ks - max(ks) / 2))], max(ks)))
  }
  if (!all(k %in% ks)) stop("`k` must be numbers of predictions present in `x`.", call. = FALSE)
  k <- sort(unique(k))
  ns <- unique(x$n)
  m <- length(columns)

  header <- c(bf_power = "BF power", power = "Conv.\\ power", median_bf = "Median BF")[columns]
  spanners <- paste(vapply(k, function(ki) {
    sprintf("\\multicolumn{%d}{c}{%s}", m, if (ki == 1) "1 prediction" else paste0(ki, " predictions"))
  }, character(1)), collapse = " & ")
  cmidrules <- paste(vapply(seq_along(k), function(i) {
    s <- 2 + (i - 1) * m
    sprintf("\\cmidrule(lr){%d-%d}", s, s + m - 1)
  }, character(1)), collapse = " ")
  sub_header <- paste0(" & ", paste(rep(header, length(k)), collapse = " & "), " \\\\")

  fmt <- c(bf_power = latex_pct, power = latex_pct, median_bf = latex_bf)
  body <- vapply(ns, function(ni) {
    cells <- unlist(lapply(k, function(ki) {
      row <- x[x$n == ni & x$k == ki, , drop = FALSE]
      vapply(columns, function(cn) fmt[[cn]](row[[source_col[[cn]]]]), character(1))
    }))
    paste0(ni, " & ", paste(cells, collapse = " & "), " \\\\")
  }, character(1))

  s <- attr(x, "settings")
  note_parts <- c(
    "Each row is one sample size ($N$ per prediction). Columns show results for the numbers of predictions indicated (joint).",
    if ("bf_power" %in% columns) sprintf("Bayes factor power is the probability that $\\mathrm{BF}(jH_A~\\mathrm{vs~UBM}) > %s$.", format(s$tau)),
    if ("power" %in% columns) sprintf("Conventional power is the probability that all tests are significant (exact test, $\\alpha = %s$%s).",
                                      format(s$alpha), if (isTRUE(s$bonferroni)) ", Bonferroni-corrected" else ""),
    if ("median_bf" %in% columns) "Median BF is the median $\\mathrm{BF}(jH_A~\\mathrm{vs~UBM})$."
  )

  tex <- paste(c(
    "\\begin{table}[ht]",
    "\\centering",
    sprintf("\\caption{%s}", caption),
    if (!is.null(label)) sprintf("\\label{%s}", label),
    "\\begin{threeparttable}",
    sprintf("\\begin{tabular}{c%s}", strrep("c", m * length(k))),
    "\\toprule",
    sprintf("$N$ & %s \\\\", spanners),
    cmidrules,
    sub_header,
    "\\midrule",
    body,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]",
    sprintf("\\footnotesize \\item[] \\textit{Note.} %s", paste(note_parts, collapse = " ")),
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}"
  ), collapse = "\n")

  if (isTRUE(standalone)) {
    tex <- paste(c("\\documentclass[11pt]{article}",
                   "\\usepackage{booktabs}",
                   "\\usepackage[flushleft]{threeparttable}",
                   "\\usepackage{amsmath}",
                   "\\usepackage{textcomp}",
                   "\\begin{document}",
                   tex,
                   "\\end{document}"), collapse = "\n")
  }
  structure(tex, class = "manypred_latex")
}

#' @export
print.manypred_latex <- function(x, ...) {
  cat(x, "\n", sep = "")
  invisible(x)
}

# Percent and Bayes factor cells, as in the app's APA table export.
latex_pct <- function(x) if (is.na(x) || !is.finite(x)) "---" else paste0(round(x * 100, 1), "\\%")

latex_bf <- function(x) {
  if (is.na(x) || !is.finite(x) || x <= 0) return("---")
  ex <- floor(log10(x))
  if (ex == 0) return(as.character(round(x, 1)))
  m <- round(x / 10^ex, 1)
  paste0("$", m, " \\times 10^{", ex, "}$")
}
