
<!-- README.md is generated from README.Rmd. Please edit that file -->

# positively <a href="https://r-causal.github.io/positively/"><img src="man/figures/logo.png" align="right" height="138" alt="positively website" /></a>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/r-causal/positively/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/r-causal/positively/actions/workflows/R-CMD-check.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/positively)](https://CRAN.R-project.org/package=positively)
<!-- badges: end -->

positively provides diagnostics for positivity violations and
extrapolation in causal inference. Causal effect estimates rest on the
positivity assumption, which requires that, within each covariate
stratum of the target population, the exposure levels under study have
positive probability for a discrete exposure or positive conditional
density for a continuous exposure. Limited support can produce extreme
weights and unstable estimates in inverse probability weighting. With
outcome regression, it can require predictions for exposure and
covariate combinations that are poorly represented in the data. Both
approaches can yield biased estimates.

## Installation

You can install positively from CRAN with:

``` r
install.packages("positively")
```

You can install the development version from
[GitHub](https://github.com/r-causal/positively) with:

``` r
# install.packages("pak")
pak::pak("r-causal/positively")
```

## Example

`check_positivity()` detects the exposure type, or uses the one you
declare in `exposure_type`, and runs the diagnostics appropriate to that
type. The simulated dataset `pos_violations` contains two known
problems. Exposure is impossible in one subgroup, a structural
positivity violation. In the tails of `x1`, the estimated probability of
exposure (the propensity score) approaches zero or one, a practical
positivity problem.

``` r
library(positively)

check <- check_positivity(pos_violations, exposure, c(x1, x2, region))
#> ℹ Treating `.exposure` as binary. Set `exposure_type` explicitly to override.
check
#> 
#> ── Positivity check ────────────────────────────────────────────────────────────
#> Exposure: "exposure" (binary); 1000 observations; covariates x1, x2, and region
#> 
#> ── port ────────────────────────────────────────────────────────────────────────
#> 204 subgroups reported, 3 with low support
#> Rule: prevalence at or below 0.05 or at or above 0.95 among subgroups of at
#> least 5% of the sample
#> 
#> ── extrapolation ───────────────────────────────────────────────────────────────
#> Geometric variability 0.144
#> 999 of 1000 have an opposite-exposure unit within one geometric variability;
#> 784 of 1000 fall in the opposite hull
#> 
#> ── edp ─────────────────────────────────────────────────────────────────────────
#> Data variant over 2 intervention values; edp 0.013 to 144.662
#> 
#> ℹ `sniff_violations()` for what was found, `$port` to extract a diagnostic,
#> `summary()` for every statistic.
```

`sniff_violations()` combines the findings from all diagnostics into one
table. The `threshold` column gives the cutoff used to identify each
finding, or `NA` when there is no single numeric cutoff.

``` r
sniff_violations(check)
#> # A tibble: 5 × 7
#>   diagnostic    scope    label                      n statistic  value threshold
#>   <chr>         <chr>    <chr>                  <int> <chr>      <dbl>     <dbl>
#> 1 port          subgroup x1<-0.5027               305 prevalen… 0.0459     0.05 
#> 2 port          subgroup x1>=0.9626 & x1<1.154     53 prevalen… 0.962      0.95 
#> 3 port          subgroup x2>=1.063 & region=b      69 prevalen… 0          0.05 
#> 4 extrapolation overall  beyond one geometric …     1 prop_sup… 0.999      0.144
#> 5 extrapolation overall  outside the opposite-…   216 prop_in_… 0.784     NA
```

The positivity regression tree (PoRT) algorithm, stored as `port` in the
result, describes each reported subgroup with a rule based on the
covariates. Extract it with `check$port` and use `tidy()` to retrieve
one row per subgroup. A subgroup has `low_support = TRUE` if it contains
at least a fraction `alpha` of the sample and its exposure prevalence is
at most `beta` or at least `1 - beta`.

``` r
library(dplyr)

check$port |>
  tidy() |>
  filter(low_support)
#> # A tibble: 3 × 7
#>   subgroup   description  exposure_level     n proportion prevalence low_support
#>   <chr>      <chr>        <chr>          <int>      <dbl>      <dbl> <lgl>      
#> 1 x1         x1<-0.5027   1                305      0.305     0.0459 TRUE       
#> 2 x1         x1>=0.9626 … 1                 53      0.053     0.962  TRUE       
#> 3 x2, region x2>=1.063 &… 1                 69      0.069     0      TRUE
```

The three flagged subgroups correspond to the two simulated problems.
The subgroup defined by `region` and `x2` contains no exposed subjects.
The two subgroups defined by `x1` have exposure prevalences close to
zero and one, respectively.

## Learn more

- [Getting started with
  positively](https://r-causal.github.io/positively/articles/positively.html)
  walks through `check_positivity()` and its results. You can also open
  it in R with `vignette("positively")`.
- The [package website](https://r-causal.github.io/positively/) includes
  the function reference and additional vignettes.
