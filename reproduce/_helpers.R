# Helpers shared by the scripts (loaded with source("_helpers.R")).
# Results are written to the folder "results" next to the scripts.
suppressPackageStartupMessages(library(manypred))
out_dir <- "results"; dir.create(out_dir, showWarnings = FALSE)
out_file <- function(name) file.path(out_dir, name)

# A data frame as a clean table in a PDF; `blocks` is a named list of data frames
# (every name becomes a heading above its block).
table_pdf <- function(blocks, file, title = NULL, digits = 4) {
  one <- function(v) if (is.na(v)) "" else if (v == round(v) && abs(v) < 1e6) formatC(v, format = "d", big.mark = ",") else formatC(v, digits = digits, format = "g")
  fmt <- function(x) if (is.numeric(x)) vapply(x, one, "") else as.character(x)
  blocks <- lapply(blocks, function(d) { d <- as.data.frame(lapply(d, fmt), check.names = FALSE, stringsAsFactors = FALSE); d })
  rows <- sum(vapply(blocks, nrow, 1L)) + 4 * length(blocks) + 2
  grDevices::pdf(file, width = 7.5, height = max(2.2, 0.28 * rows + 0.6), family = "Times")
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(0.3, 0.5, 0.3, 0.5))     # the device is closed on exit, so there is nothing to restore
  graphics::plot.new(); graphics::plot.window(xlim = c(0, 1), ylim = c(rows, 0))
  y <- 0.8
  if (!is.null(title)) { graphics::text(0, y, title, adj = c(0, 0.5), font = 2, cex = 1.05); y <- y + 1.6 }
  for (i0 in seq_along(blocks)) {
    nm <- if (is.null(names(blocks))) "" else names(blocks)[i0]
    d <- blocks[[i0]]; nc <- ncol(d)
    if (nzchar(nm)) { graphics::text(0, y, nm, adj = c(0, 0.5), font = 3, cex = 0.95); y <- y + 1 }
    hdr <- sub("median BF\\(", "median BF\n(", names(d)); hdr <- sub("maximum BF\\(", "maximum BF\n(", hdr)
    w <- vapply(seq_len(nc), function(j) max(nchar(c(strsplit(hdr[j], "\n")[[1]], d[[j]]))) + 5, 1)
    xs <- 0.02 + 0.96 * cumsum(w) / sum(w)
    graphics::segments(0, y - 0.45, 1, y - 0.45)
    graphics::text(xs, y + 0.15, hdr, adj = c(1, 0.5), font = 2, cex = 0.9)
    graphics::segments(0, y + 0.75, 1, y + 0.75); y <- y + 0.3
    for (i in seq_len(nrow(d))) graphics::text(xs, y + i, unlist(d[i, ]), adj = c(1, 0.5), cex = 0.9)
    y <- y + nrow(d) + 0.5; graphics::segments(0, y, 1, y); y <- y + 1.4
  }
  invisible(file)
}
plot_pdf <- function(p, file, width = 7, height = 4.5) ggplot2::ggsave(file, p, width = width, height = height, device = grDevices::cairo_pdf)
