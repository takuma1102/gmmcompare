# Plot the sensitivity of GMM estimates to the instrument lag depth

One panel per GMM variant, tracing the coefficient and its confidence
interval as the maximum instrument lag (or the instrument count) grows.
The bias-corrected method-of-moments estimate is drawn as a horizontal
line and the range between the within and pooled OLS estimates is
shaded.

## Usage

``` r
# S3 method for class 'gmm_lag_sensitivity'
autoplot(object, x = c("maxlag", "instruments"), band = TRUE, ...)
```

## Arguments

- object:

  A `gmm_lag_sensitivity` from
  [`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md).

- x:

  Horizontal axis: `"maxlag"` (the maximum instrument lag, default) or
  `"instruments"` (the resulting number of instruments).

- band:

  If `TRUE` (default), shade the range between the within and pooled OLS
  estimates.

- ...:

  Unused.

## Value

A ggplot2 object.

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
sens <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
autoplot(sens)
```
