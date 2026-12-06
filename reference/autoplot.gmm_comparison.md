# Plot a comparison of dynamic panel estimators

Draws the results of
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md).
Three views are available:

## Usage

``` r
# S3 method for class 'gmm_comparison'
autoplot(
  object,
  type = c("coef", "diagnostics", "longrun"),
  terms = NULL,
  methods = NULL,
  truth = NULL,
  band = TRUE,
  ...
)

# S3 method for class 'gmm_coef_tbl'
autoplot(object, truth = NULL, conf_level = 0.95, ...)
```

## Arguments

- object:

  A `gmm_comparison` from
  [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
  (or a `gmm_coef_tbl` for the coefficient method).

- type:

  Which view to draw; see above.

- terms:

  Optional character vector of terms to show (default: all).

- methods:

  Optional character vector of methods to show (default: all).

- truth:

  Optional named numeric vector of true coefficient values, drawn as
  dashed reference lines (for simulated data, e.g.
  `attr(sim_dpd(...), "truth")`).

- band:

  If `TRUE` (default), shade the range between the within and pooled OLS
  estimates when both are present.

- ...:

  Unused.

- conf_level:

  Confidence level named in the caption of the coefficient-table method.

## Value

A ggplot2 object.

## Details

- `type = "coef"` (default): a forest plot with one panel per
  coefficient and one row per estimator, showing point estimates and
  confidence intervals. For a model with a single lag of the outcome,
  the range between the within and pooled OLS estimates – which bracket
  a consistent estimate of the autoregressive coefficient – is shaded.

- `type = "diagnostics"`: the instrument count of each estimator against
  the number of units, and the p-values of the Hansen test and of the
  tests for first- and second-order serial correlation.

- `type = "longrun"`: the persistence (sum of autoregressive
  coefficients) and the long-run effects of the covariates from
  [`long_run()`](https://takuma1102.github.io/gmmcompare/reference/long_run.md).

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
autoplot(cmp, truth = attr(df, "truth"))

autoplot(cmp, type = "diagnostics")

autoplot(cmp, type = "longrun")
```
