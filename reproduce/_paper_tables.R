# Tables in the layout of the article (loaded with source("_paper_tables.R")): every table is written as a
# LaTeX file and turned into a PDF if pdflatex is installed (it is on Binder).

# number without the leading zero
nz <- function(x, digits) sub("^0\\.", ".", formatC(x, format = "f", digits = digits))
lt10 <- function(p) sprintf("$<10^{%d}$", as.integer(ceiling(log10(p))))
# conventional power
f_power <- function(p) vapply(p, function(v) {
  if (v < 1e-5) lt10(v) else if (v < 1e-4) sub("^0", "", format(signif(v, 1), scientific = FALSE))
  else if (v < 0.01) sub("^0", "", format(signif(v, 2), scientific = FALSE))
  else if (v >= 0.995) nz(v, 3) else nz(v, 2) }, "")
# Bayes factor power
f_prob <- function(p) vapply(p, function(v) if (v >= 0.995) "$\\approx 1$" else nz(v, 2), "")
big <- function(x) formatC(x, format = "d", big.mark = "{,}")

paper_table <- function(name, number, caption, cols, body, note, width = 6.5, height = 4, size = "\\normalsize") {
  dir <- "results"; dir.create(dir, showWarnings = FALSE)
  tex <- c(sprintf("\\documentclass[11pt,border=10pt,varwidth=%.2fin]{standalone}", width),
    "\\usepackage{booktabs,multirow,amsmath,amssymb,graphicx}",
    "\\begin{document}",
    sprintf("\\textbf{Table %s}\\par\\medskip", number),
    sprintf("\\textit{%s}\\par\\medskip", caption),
    "{\\centering", size,
    sprintf("\\resizebox{\\ifdim\\width>\\linewidth\\linewidth\\else\\width\\fi}{!}{\\begin{tabular}{%s}", cols),
    "\\toprule", body, "\\bottomrule", "\\end{tabular}}\\par}",
    "\\medskip{\\footnotesize \\textit{Note.} ", note, "\\par}", "\\end{document}")
  texfile <- file.path(dir, paste0(name, ".tex"))
  writeLines(tex, texfile)
  if (nzchar(Sys.which("pdflatex"))) {
    system2("pdflatex", c("-interaction=batchmode", "-halt-on-error", paste0("-output-directory=", dir), shQuote(texfile)), stdout = FALSE)
    unlink(file.path(dir, paste0(name, c(".aux", ".log"))))
    if (file.exists(file.path(dir, paste0(name, ".pdf")))) cat("Table written to", file.path(dir, paste0(name, ".pdf")), "\n")
    else cat("pdflatex failed; the table is in", texfile, "\n")
  } else cat("pdflatex not found; the table is in", texfile, "\n")
  invisible(texfile)
}

# Tables 7 and 8: minimum sample size for a target power. d: result of find_n() for .80, .90 and .95.
sample_size_rows <- function(d, ratio_digits) {
  unlist(lapply(c(0.8, 0.9, 0.95), function(t) {
    a <- d[abs(d$target - t) < 1e-9 & d$method == "conventional", ]; b <- d[abs(d$target - t) < 1e-9 & d$method == "bf_ubm", ]
    r <- a$total_n / b$total_n
    ratio <- if (ratio_digits == "auto" && abs(r - round(r)) < 0.1) sprintf("%.0f", r) else sprintf("%.1f", r)
    c(sprintf("\\multirow{2}{*}{%d\\%%}", as.integer(round(100 * t))),
      sprintf("& Conventional power & %d & %.*f\\%% & %s & \\multirow{2}{*}{%s-to-1}\\\\", a$n, if (ratio_digits == "auto") 1L else 2L, 100 * a$power, big(a$total_n), ratio),
      sprintf("& BF power for $jH_A$~vs.~$UBM$ & %d & %.*f\\%% & %s \\\\[4pt]", b$n, if (ratio_digits == "auto") 1L else 2L, 100 * b$power, big(b$total_n)))
  }))
}
sample_size_head <- c("Target power & Method & $N$ per group & Achieved power & Total $N$ & Ratio \\\\", "\\midrule")
