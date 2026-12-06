# Sensitivity of GMM estimates to the instrument lag depth

Re-estimates difference and system GMM, with full and collapsed
instrument sets, for a range of maximum instrument lags, and collects
one coefficient together with the instrument count and the Hansen test
at each depth. GMM estimates that move with the number of instruments,
or a Hansen p-value that drifts towards one, are the classic symptoms of
instrument proliferation (Roodman 2009); the bias-corrected method of
moments and the within / pooled OLS estimates are attached as reference
levels.

## Usage

``` r
gmm_lag_sensitivity(
  data,
  outcome,
  unit,
  time,
  covariates = NULL,
  predetermined = NULL,
  endogenous = NULL,
  lags = 1L,
  maxlags = NULL,
  methods = c("DGMM", "DGMM-c", "SGMM", "SGMM-c"),
  term = NULL,
  time_effects = TRUE,
  step = c("two", "one"),
  iv_level = c("diff", "level", "none"),
  conf_level = 0.95
)
```

## Arguments

- data:

  A long-format data frame with one row per unit and period.

- outcome:

  Name of the numeric outcome column.

- unit, time:

  Names of the unit and time identifier columns. `time` must be a
  regularly spaced numeric period index (for example the year); gaps are
  allowed and treated as missing periods.

- covariates:

  Optional character vector of time-varying regressor columns. They are
  treated as strictly exogenous unless listed in `predetermined` or
  `endogenous`. Lagged covariates can be created with
  [`panel_lags()`](https://takuma1102.github.io/gmmcompare/reference/panel_lags.md).

- predetermined, endogenous:

  Optional subsets of `covariates` to treat as predetermined (correlated
  with past errors only) or endogenous (correlated with past and current
  errors).

- lags:

  Number of lags \\p\\ of the outcome in the model.

- maxlags:

  Integer vector of maximum instrument lags to try (each at least 2).
  Defaults to every depth from 2 to the number of periods minus one,
  thinned to at most ten values.

- methods:

  GMM variants to trace; any of `"DGMM"`, `"DGMM-c"`, `"SGMM"` and
  `"SGMM-c"`.

- term:

  The coefficient to trace. Defaults to the first lag of the outcome.

- time_effects:

  If `TRUE` (default), include period dummies.

- step:

  `"two"` (default) for the two-step estimator with Windmeijer-corrected
  standard errors, or `"one"` for the one-step estimator with
  cluster-robust standard errors.

- iv_level:

  How strictly exogenous covariates instrument the level equation of
  system GMM: `"diff"` (default) uses \\\Delta x\_{it}\\, which is valid
  when changes in the covariates are uncorrelated with the unit effects
  (the Blundell–Bond type assumption); `"level"` uses \\x\_{it}\\
  itself, which additionally requires the covariates to be uncorrelated
  with the unit effects (the default of
  [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) and of `iv()`
  in `xtabond2`); `"none"` uses the covariates in the differenced
  equation only. Ignored for difference GMM.

- conf_level:

  Confidence level for the reported intervals.

## Value

A data frame of class `gmm_lag_sensitivity` with columns `method`,
`maxlag`, `term`, `estimate`, `std.error`, `conf.low`, `conf.high`,
`n_instruments`, `hansen_p` and `ar2_p`. The attribute `"reference"`
holds the pooled OLS, within and bias-corrected estimates of the same
coefficient, and `"n_units"` the number of units.

## References

Roodman, D. (2009). A note on the theme of too many instruments. *Oxford
Bulletin of Economics and Statistics*, 71(1), 135–158.
[doi:10.1111/j.1468-0084.2008.00542.x](https://doi.org/10.1111/j.1468-0084.2008.00542.x)

## See also

[`autoplot.gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_lag_sensitivity.md),
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
sens <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
head(sens)
#> GMM lag-depth sensitivity for `L1.y`
#>   reference: OLS = 0.698 | FE = 0.333 | BCMM = 0.454
#> 
#>  method maxlag estimate std.error conf.low conf.high n_instruments hansen_p
#>    DGMM      2    0.512     0.066    0.383     0.640            11    0.271
#>    DGMM      3    0.485     0.061    0.365     0.605            15    0.371
#>    DGMM      4    0.501     0.059    0.384     0.618            18    0.546
#>    DGMM      5    0.457     0.064    0.331     0.582            20    0.196
#>    DGMM      6    0.457     0.064    0.331     0.582            21    0.252
#>  DGMM-c      2    0.462     0.066    0.332     0.592             7         
#>  ar2_p
#>  0.726
#>  0.681
#>  0.717
#>  0.604
#>  0.604
#>  0.594
```
