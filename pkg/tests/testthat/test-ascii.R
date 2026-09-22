# CRAN requires ASCII-only R code, and a literal relation symbol read in the C
# locale silently breaks identical() comparisons with the package's own
# constants. Guard against both.

test_that("package and test sources are ASCII only", {
  skip_if_not(dir.exists(testthat::test_path("..", "..", "R")),
              "R sources are not available when the installed package is tested")
  files <- c(list.files(testthat::test_path("..", "..", "R"), full.names = TRUE),
             list.files(testthat::test_path(), pattern = "\\.R$", full.names = TRUE))
  for (f in files) {
    lines <- readLines(f, warn = FALSE, encoding = "bytes")
    expect_false(any(grepl("[^\x01-\x7F]", lines, perl = TRUE, useBytes = TRUE)),
                 info = basename(f))
  }
})

test_that("internal relation symbols are the UTF-8 arrows the app uses", {
  expect_identical(.LE, intToUtf8(0x2264))
  expect_identical(.GE, intToUtf8(0x2265))
})
