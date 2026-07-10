# Bayes Factor Power Analysis for Binomial Predictions

Shiny apps accompanying the manuscript:

> Jekel, M., Regenwetter, M., & Chen, M. (manuscript in preparation). *You may not be so powerless after all.*

Two variants are provided:

- **`app_one_binom.r`** — single proportion per prediction (one group, θ_A vs. H₀)
- **`app_two_binom.r`** — two proportions per prediction (treatment vs. control, θ_t and θ_c)

## What the apps do

The apps compute prospective power and Bayes factor power for joint order-constrained hypotheses about binomial proportions. Key features:

- Bayes factor power curves and heatmaps across sample sizes and numbers of predictions
- Joint BF power for the conjunction of multiple predictions (jH_A vs. UBM, jH_0 vs. UBM, jH_A vs. jH_0)
- Conventional (frequentist) power for comparison
- Weighted median BF
- Sample size calculator (given target power)
- Data analysis tool for entering observed counts and computing component and joint BFs
- APA 7-style PDF + LaTeX table export
- CSV export of all results
- Session save/restore

A live version is available at https://modeling-for-everyone.space/posts/bf_power/

App manuals are available at https://osf.io/w9pjz/

## Citation

If you use this software in your research, please cite the accompanying manuscript:

> Jekel, M., Regenwetter, M., & Chen, M. (manuscript in preparation). *You may not be so powerless after all.*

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

## License

MIT © Marc Jekel, Michel Regenwetter, Meichai Chen
