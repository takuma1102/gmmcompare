# Difference and system GMM for linear dynamic panel models

Native implementation of the Arellano–Bond (1991) difference GMM
estimator and the Arellano–Bover (1995) / Blundell–Bond (1998) system
GMM estimator for \$\$y\_{it} = \sum\_{l=1}^{p} \alpha_l y\_{i,t-l} +
x\_{it}'\beta + \delta_t + \mu_i + u\_{it},\$\$ with full or collapsed
instrument sets (Roodman 2009), one-step robust or two-step standard
errors with the Windmeijer (2005) correction, the Hansen and Sargan
tests of the overidentifying restrictions, and the Arellano–Bond tests
for serial correlation.

## Usage

``` r
dpd_gmm(
  data,
  outcome,
  unit,
  time,
  covariates = NULL,
  predetermined = NULL,
  endogenous = NULL,
  lags = 1L,
  transformation = c("difference", "system"),
  collapse = FALSE,
  step = c("two", "one"),
  maxlag = Inf,
  time_effects = TRUE,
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

- transformation:

  `"difference"` for difference GMM or `"system"` for system GMM.

- collapse:

  If `TRUE`, collapse the GMM-type instruments.

- step:

  `"two"` (default) for the two-step estimator with Windmeijer-corrected
  standard errors, or `"one"` for the one-step estimator with
  cluster-robust standard errors.

- maxlag:

  Largest lag of the instrumenting variables used for the differenced
  equation (an integer of at least 2, or `Inf` for all available lags).

- time_effects:

  If `TRUE` (default), include period dummies.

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

An object of class `c("dpd_gmm", "dpd_fit")` with elements
`coefficients` and `vcov` (all parameters, including time dummies),
`coef_table` (the tidy table of slope coefficients, class
`gmm_coef_tbl`), `diagnostics` (one row, class `gmm_diag_tbl`) and
`details` (instrument counts by block, one- and two-step results).
[`print()`](https://rdrr.io/r/base/print.html) shows the slope
coefficients and the specification tests;
[`summary()`](https://rdrr.io/r/base/summary.html) also lists the period
dummies and the constant. [`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) work as usual.

## Details

**Equations and instruments.** The differenced equation is used for
periods \\p+2, \dots, T\\; system GMM adds the level equation for
periods \\p+1, \dots, T\\. Missing observations are handled by zeroing
the corresponding rows, so unbalanced panels are supported.

- *Lagged outcome*: levels dated \\t-2\\ and earlier (up to `maxlag`)
  instrument the differenced equation; the lagged difference \\\Delta
  y\_{i,t-1}\\ instruments the level equation.

- *Strictly exogenous covariates* (`covariates`): \\\Delta x\_{it}\\ is
  a standard instrument for the differenced equation. For the level
  equation see `iv_level`.

- *Predetermined* / *endogenous covariates*: levels dated \\t-1\\ /
  \\t-2\\ and earlier instrument the differenced equation; \\\Delta
  x\_{it}\\ / \\\Delta x\_{i,t-1}\\ instruments the level equation.

- *Time effects*: period dummies are included as regressors and
  instrument themselves (in the level equation for system GMM, where a
  constant is also included).

With `collapse = FALSE` every GMM-type instrument gets a separate column
per period; with `collapse = TRUE` there is one column per lag distance,
which keeps the instrument count linear in \\T\\.

**Weighting.** The one-step weighting matrix uses the first-difference
covariance structure of i.i.d. errors (the matrix `H` of Arellano and
Bond; for system GMM the "full" variant that also carries the
covariances between differenced and level errors). The two-step
estimator uses the cluster covariance of the one-step moments.
Generalised inverses are used when the weighting matrix is singular.

**Numerical agreement with other software.** Difference GMM reproduces
[`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) to numerical
precision (coefficients, robust and Windmeijer standard errors, Hansen
statistic, serial-correlation tests) and the published `xtabond2`
results for the Arellano–Bond employment equation. System GMM reproduces
`plm::pgmm(transformation = "ld")` when `iv_level = "level"`.

## References

Arellano, M. and Bond, S. (1991). Some tests of specification for panel
data: Monte Carlo evidence and an application to employment equations.
*Review of Economic Studies*, 58(2), 277–297.
[doi:10.2307/2297968](https://doi.org/10.2307/2297968)

Arellano, M. and Bover, O. (1995). Another look at the instrumental
variable estimation of error-components models. *Journal of
Econometrics*, 68(1), 29–51.
[doi:10.1016/0304-4076(94)01642-D](https://doi.org/10.1016/0304-4076%2894%2901642-D)

Blundell, R. and Bond, S. (1998). Initial conditions and moment
restrictions in dynamic panel data models. *Journal of Econometrics*,
87(1), 115–143.
[doi:10.1016/S0304-4076(98)00009-8](https://doi.org/10.1016/S0304-4076%2898%2900009-8)

Roodman, D. (2009). A note on the theme of too many instruments. *Oxford
Bulletin of Economics and Statistics*, 71(1), 135–158.
[doi:10.1111/j.1468-0084.2008.00542.x](https://doi.org/10.1111/j.1468-0084.2008.00542.x)

Windmeijer, F. (2005). A finite sample correction for the variance of
linear efficient two-step GMM estimators. *Journal of Econometrics*,
126(1), 25–51.
[doi:10.1016/j.jeconom.2004.02.005](https://doi.org/10.1016/j.jeconom.2004.02.005)

## See also

[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md),
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
fit <- dpd_gmm(df, "y", "id", "t", covariates = "x",
               transformation = "system", collapse = TRUE)
fit
#> System GMM (collapsed), two-step
#>   outcome: y | units: 150 | observations: 900 | instruments: 14
#> 
#>  term estimate std.error statistic p.value conf.low conf.high
#>  L1.y   0.5242    0.0341   15.3879  0.0000   0.4575    0.5910
#>     x   0.9622    0.0499   19.2646  0.0000   0.8643    1.0601
#> 
#> Hansen J: chi2(6) = 6.526, p = 0.367 | Sargan: chi2(6) = 7.269, p = 0.297
#> Serial correlation: AR(1) z = -7.383, p = 0.000 | AR(2) z = -0.314, p = 0.753
#> Instrument columns:
#>   GMM (diff. eq.): lags of the outcome [5]
#>   GMM (level eq.): lagged differences of the outcome [1]
#>   IV (diff. eq.): differenced covariates [1]
#>   IV (level eq.): differenced covariates [1]
#>   IV (level eq.): constant and time dummies [6]
```
