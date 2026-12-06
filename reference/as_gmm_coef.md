# Coerce estimation results to the tidy coefficient table

Converts a fitted model into the common coefficient schema used by
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
(class `gmm_coef_tbl`), so that results obtained elsewhere can be put
next to the native estimators with
[`bind_gmm()`](https://takuma1102.github.io/gmmcompare/reference/bind_gmm.md).

## Usage

``` r
as_gmm_coef(x, ...)

# S3 method for class 'dpd_fit'
as_gmm_coef(x, method = NULL, ...)

# S3 method for class 'gmm_comparison'
as_gmm_coef(x, ...)

# S3 method for class 'gmm_coef_tbl'
as_gmm_coef(x, method = NULL, ...)

# S3 method for class 'data.frame'
as_gmm_coef(x, method = NULL, conf_level = 0.95, ...)

# S3 method for class 'pgmm'
as_gmm_coef(
  x,
  method = NULL,
  terms = NULL,
  rename = NULL,
  conf_level = 0.95,
  robust = TRUE,
  ...
)

# Default S3 method
as_gmm_coef(
  x,
  method = NULL,
  terms = NULL,
  rename = NULL,
  conf_level = 0.95,
  ...
)
```

## Arguments

- x:

  An object to coerce: a fit from
  [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
  or
  [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md),
  a `gmm_comparison`, a `pgmm` object from plm, a data frame, or any
  model object with [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) methods.

- ...:

  Passed to methods.

- method:

  Label of the estimator in the `method` column. Defaults to the label
  stored in the object, or to its class.

- conf_level:

  Confidence level for the intervals.

- terms:

  Optional character vector of coefficient names to keep. Defaults to
  all coefficients (for `pgmm` objects: all except the time dummies).

- rename:

  Optional named character vector mapping coefficient names of `x` to
  the term names used in the comparison, e.g. `c("lag(n, 1)" = "L1.n")`.
  For `pgmm` objects, names of the form `lag(v, k)` are translated to
  `Lk.v` automatically, including the names that `plm` gives to several
  lags at once (`lag(v, 1:2)` becomes `L1.v` and `L2.v`).

- robust:

  For `pgmm` objects: if `TRUE` (default) use the robust covariance
  matrix
  ([`plm::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html),
  which applies the Windmeijer correction to two-step fits).

## Value

A `gmm_coef_tbl`: a data frame with columns `method`, `term`,
`estimate`, `std.error`, `statistic`, `p.value`, `conf.low`,
`conf.high`, `engine` and `note`.

## Examples

``` r
df <- sim_dpd(N = 100, T = 6, seed = 1)
fit <- bcmm(df, "y", "id", "t", covariates = "x")
as_gmm_coef(fit)
#>  method term estimate std.error statistic p.value conf.low conf.high     engine
#>    BCMM L1.y   0.4916    0.0452   10.8807  0.0000   0.4031    0.5802 gmmcompare
#>    BCMM    x   0.9702    0.0467   20.7690  0.0000   0.8786    1.0617 gmmcompare

# Any table with `term`, `estimate` and `std.error` columns works too:
as_gmm_coef(data.frame(term = c("L1.y", "x"), estimate = c(0.48, 1.02),
                       std.error = c(0.05, 0.04)), method = "Stata")
#>  method term estimate std.error statistic p.value conf.low conf.high   engine
#>   Stata L1.y   0.4800    0.0500    9.6000  0.0000   0.3820    0.5780 external
#>   Stata    x   1.0200    0.0400   25.5000  0.0000   0.9416    1.0984 external
```
