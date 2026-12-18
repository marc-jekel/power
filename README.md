# You May Not Be So Powerless After All — Shiny Apps & R Package

Companion Shiny apps and R package for:

> Jekel, M., Regenwetter, M., Cavagnaro, D. R., & Chen, M. (in preparation). *You may not be so powerless after all.*

## Background

Conventional wisdom holds that testing many predictions simultaneously either destroys statistical power or requires impossibly large samples. This paper turns that on its head: when a theory's predictions are cast as a logical conjunction — a single, highly parsimonious *joint* prediction — power *increases* rapidly with the number of orthogonal component hypotheses. In Bayesian order-constrained inference, the strength of evidence likewise accumulates dramatically, even for remarkably small sample sizes.

The apps operationalize this framework for one-sided hypotheses about binomial proportions, covering both frequentist and Bayesian (Bayes factor) power analysis for joint order-constrained models.

## Apps

Two variants are provided depending on study design:

- **`app_one_binom.r`** — one proportion per prediction, with one-sided hypotheses H₀: θ ≤ θ₀ and H_A: θ > θ₀ (one group, e.g., "behavior occurs more often than chance")
- **`app_two_binom.r`** — two proportions per prediction, with one-sided hypotheses about the difference θ_t − θ_c (treatment vs. control, e.g., "treatment group shows higher rate than control")

## Features

- Bayes factor power for joint predictions (jH_A against the unconstrained baseline model or against jH_0), with power curves and heatmaps across sample sizes and numbers of predictions
- Conventional (frequentist) power for comparison, as "all tests significant" (conjunction) or "at least one test significant" (disjunction), with optional Bonferroni correction
- Mean and median Bayes factors for the joint prediction and for each prediction alone
- Minimum sample size for a target power
- Data analysis tool: enter observed counts and compute component and joint Bayes factors

Further app features (described in the manuals): "support" wording instead of "power" when an assumed effect lies outside H_A, a stability check for the sample size search, APA 7-style PDF and LaTeX table export, CSV export of all results, and saving and restoring a session.

A live version is available at https://modeling-for-everyone.eu/posts/bf_power/

App manuals (PDF and LaTeX source) are in the [`manuals/`](manuals/) folder, one for each app.

## Reproducing the paper

The folder [`reproduce/`](reproduce/) contains one R script for each computed table and figure of the paper (Tables 1, 3, 4, 5, 6, 7, 8; the figures of the power curves, the Bayes factor distribution and the violated predictions; the illustrative data analysis in the appendix). `reproduce/run_all.R` runs all of them. The scripts use the R package `manypred` (see below). The project page lists them with downloads: https://modeling-for-everyone.eu/posts/bf_power/#reproduce

## Citation

If you use this software in your research, please cite the accompanying manuscript:

> Jekel, M., Regenwetter, M., Cavagnaro, D. R., & Chen, M. (in preparation). *You may not be so powerless after all.*

This work benefited from the help of AI (Claude, Sonnet 4.6).

## Requirements

R packages: `shiny`, `shinyjs`, `bslib`, `DT`, `plotly`, `shinycssloaders`, `ggplot2`, `patchwork`, `ggtext`, `officer`, `flextable`, `withr`

```r
install.packages(c("shiny", "shinyjs", "bslib", "DT", "plotly", "shinycssloaders",
                   "ggplot2", "patchwork", "ggtext", "officer", "flextable", "withr"))
```

The *Save PDF + LaTeX* button calls `pdflatex`, so a LaTeX installation must be available on the machine that runs the app.

## Usage

```r
shiny::runApp("app_one_binom.r")
# or
shiny::runApp("app_two_binom.r")
```

## R package

The [`pkg/`](pkg/) directory contains **manypred**, an R package that extracts
the apps' computational core into a scriptable, tested API — the same power,
Bayes factor power, sample size search, and data analysis, callable from a
script instead of a browser. See [`pkg/README.md`](pkg/README.md) for details
and `vignette("manypred")` for a walkthrough that reproduces every numbered
table in the manuscript.

```r
# install.packages("remotes")
remotes::install_github("marc-jekel/power", subdir = "pkg")
```

The above builds quickly and skips the vignette. To have `vignette("manypred")`
work in your R session, add `build_vignettes = TRUE` (slower — knits the
vignette on install, which takes about a minute). Either way, an already
rendered copy is included in the repo at
[`pkg/doc/manypred.html`](pkg/doc/manypred.html) — open it directly, no R
required.

The apps and the package are independent: the apps do not depend on the
package, and the package does not launch the apps.

## License

MIT © Marc Jekel, Michel Regenwetter, Daniel R. Cavagnaro, Meichai Chen 
