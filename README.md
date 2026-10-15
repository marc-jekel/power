# You May Not Be So Powerless After All — Shiny Apps & R Package

Companion Shiny apps and R package for:

> Jekel, M., Regenwetter, M., Cavagnaro, D. R., & Chen, M. (in preparation). *You may not be so powerless after all.*

## Background

Conventional wisdom holds that testing many predictions simultaneously either destroys statistical power or requires impossibly large samples. This paper turns that on its head: when a theory's predictions are cast as a logical conjunction — a single, highly parsimonious *joint* prediction — power *increases* rapidly with the number of orthogonal component hypotheses. In Bayesian order-constrained inference, the strength of evidence likewise accumulates dramatically, even for remarkably small sample sizes.

The apps operationalize this framework for one-sided hypotheses about binomial proportions, covering both frequentist and Bayesian (Bayes factor) power analysis for joint order-constrained models.

## Apps

Two variants are provided depending on study design:

- **`app_one_binom.r`** — single proportion per prediction (one group: θ_A vs. H₀, e.g., "behavior occurs more often than chance")
- **`app_two_binom.r`** — two proportions per prediction (treatment vs. control: θ_t and θ_c, e.g., "treatment group shows higher rate than control")

## Features

- Bayes factor power curves and heatmaps across sample sizes and numbers of predictions
- Joint BF power for conjunctions of multiple predictions (jH_A vs. UBM, jH_0 vs. UBM, jH_A vs. jH_0)
- Conventional (frequentist) power for comparison
- Median Bayes factor
- Sample size calculator (given target power)
- Data analysis tool: enter observed counts and compute component and joint Bayes factors
- APA 7-style PDF and LaTeX table export
- CSV export of all results
- Session save and restore

A live version is available at https://modeling-for-everyone.eu/posts/bf_power/

App manuals (PDF and LaTeX source) are in the [`manuals/`](manuals/) folder.

## Citation

If you use this software in your research, please cite the accompanying manuscript:

> Jekel, M., Regenwetter, M., Cavagnaro, D. R., & Chen, M. (manuscript in preparation). *You may not be so powerless after all.*

This work benefited from the help of AI (Claude, Sonnet 4.6).

## Requirements

R packages: `shiny`, `shinyjs`, `bslib`, `DT`, `plotly`, `withr`

```r
install.packages(c("shiny", "shinyjs", "bslib", "DT", "plotly", "withr"))
```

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
