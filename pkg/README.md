# manypred

Power analysis, Bayes factor power analysis, sample size planning, and data
analysis for a theory's *joint* predictions, treated as a single
order-constrained hypothesis.

## Background

Conventional wisdom holds that testing many predictions simultaneously either
destroys statistical power or requires impossibly large samples. The
accompanying manuscript turns that on its head: when a theory's predictions
are cast as a logical conjunction — a single, highly parsimonious *joint*
prediction — power *increases* rapidly with the number of orthogonal component
hypotheses, and in Bayesian order-constrained inference, the strength of
evidence likewise accumulates dramatically, even for remarkably small sample
sizes.

`manypred` provides the underlying computations as R functions, for one-sided
hypotheses about binomial proportions, covering both frequentist and Bayesian
(Bayes factor) power analysis for joint order-constrained models — the same
computational core used by the companion Shiny apps at
<https://modeling-for-everyone.eu/posts/bf_power/>, extracted so it can be
called from a script rather than a browser.

> Jekel, M., Regenwetter, M., Cavagnaro, D. R., & Chen, M. (in preparation).
> *You may not be so powerless after all.*

## Installation

```r
# install.packages("remotes")
remotes::install_github("marc-jekel/power", subdir = "pkg")
```

The above builds quickly and skips the vignette. To have `vignette("manypred")`
work in your R session, add `build_vignettes = TRUE` (slower — knits the
vignette on install, which takes about a minute). Either way, an already
rendered copy is included in the repo at [`doc/manypred.html`](doc/manypred.html)
— open it directly, no R required.

## Designs

Every function takes `design = "one_group"` (default) or `"two_group"`:

- **one_group** — a single proportion per prediction (e.g. "behavior occurs
  more often than chance": `H0: theta <= theta0`, `HA: theta > theta0`).
- **two_group** — a treatment proportion compared with a control proportion
  per prediction (`H0: theta_exp - theta_ctrl <= cutoff`, `HA: ... > cutoff`).

A prediction's strict alternative (`theta > theta0`) is implemented as a weak
inequality moved away from the boundary by a small `epsilon` (`theta >= theta0
+ epsilon`), because the order-constrained machinery needs `>=`/`<=`. The
default `epsilon = 1e-10` matches the manuscript; it is far too small to move
any reported result.

## Usage

```r
library(manypred)

# Conventional power and Bayes factor power over a grid of sample sizes and
# numbers of joint predictions.
power_grid(n = c(5, 10, 20, 100), k = c(6, 15, 30))

# The two-group design.
power_grid(n = c(20, 40), k = c(6, 15, 30), design = "two_group")

# Minimum sample size for a target power, both conventional and Bayes factor.
find_n(target = 0.95, k = 30)

# Bayes factors for observed data (component and joint).
a <- analyze_counts(x = c(13, 11, 12, 10, 14), n = 17)
a
plot(a)                      # how the evidence accumulates (needs ggplot2, ggtext)

# Conventional power for the disjunction with Bonferroni correction.
power_grid(n = 20, k = c(1, 5, 10), rule = "any", bonferroni = TRUE, bf = FALSE)

# Plots and a LaTeX table (needs the ggplot2, ggtext and patchwork packages for the plots).
g <- power_grid(n = c(5, 10, 20, 100), k = 1:30)
plot(g)                      # power curves
plot(g, type = "heatmap")    # heatmap
latex_table(g, k = c(1, 15, 30))

# A partly correct theory: 3 of 30 predictions violated, agreement of test and Bayes factor.
v <- violated_predictions(n = c(20, 100, 500), k = 30, m = 3, theta_v = c(0.3, 0.45))
plot(v)

# Distribution of the joint Bayes factor at one sample size.
d <- bf_distribution(n = 17, k = 30)
plot(d)
```

See `vignette("manypred")` for a walk-through that reproduces every numbered
table in the manuscript from these functions.

## Relationship to the Shiny apps

This package and the two Shiny apps (`app_one_binom.r`, `app_two_binom.r`, in
the parent directory of this repository) are independent: the apps are not
built on this package, and this package does not launch the apps. The
computational core was extracted from the apps' source and is checked against
it and against the manuscript's tables in the test suite; the apps remain the
place to explore results interactively, this package the place to script and
reproduce them.

## Features

- Bayes factor power and conventional power over a grid of sample sizes and
  numbers of joint predictions (`power_grid()`)
- Minimum required sample size for a target power, conventional or Bayes
  factor (`find_n()`)
- Component and joint Bayes factors for observed data (`analyze_counts()`),
  with a plot of how the evidence accumulates across predictions
- Conventional power as conjunction or disjunction, with or without Bonferroni
  correction (`power_grid(rule = , bonferroni = )`)
- Exact distribution of the joint Bayes factor at one sample size
  (`bf_distribution()`)
- Power curves, heatmaps, violin/box plots of Bayes factor distributions, and
  the accumulation of evidence and violated predictions (`plot()` methods)
- Partly correct theories: how often the joint Bayes factor and the frequentist
  test agree when some predictions are violated (`violated_predictions()`)
- LaTeX (`booktabs`) table export (`latex_table()`)

## Citation

If you use this software in your research, please cite the accompanying
manuscript:

> Jekel, M., Regenwetter, M., Cavagnaro, D. R., & Chen, M. (in
> preparation). *You may not be so powerless after all.*

This work benefited from the help of AI (Claude, Sonnet 4.6).

## License

MIT © Marc Jekel, Michel Regenwetter, Daniel R. Cavagnaro, Meichai Chen
