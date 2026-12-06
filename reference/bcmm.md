# Bias-corrected method of moments for dynamic panel models

Native R implementation of the fixed-effects bias-corrected
method-of-moments estimator of Breitung, Kripfganz and Hayakawa (2022)
for \$\$y\_{it} = \sum\_{l=1}^{p} \alpha_l y\_{i,t-l} + x\_{it}'\beta +
\delta_t + \mu_i + u\_{it}\$\$ with strictly exogenous covariates. The
estimator corrects the first-order condition of the within
(fixed-effects) estimator for its Nickell bias, so that the resulting
moment conditions hold exactly for any fixed number of periods. It uses
no instruments and needs no assumption on the initial observations.

To our knowledge this is the first implementation of the estimator in R.
Until now it has been available through the authors' Stata command
`xtdpdbc`, whose published output `bcmm()` reproduces. Users of
`xtdpdbc` will find the corresponding options in the section on Stata
below.

## Usage

``` r
bcmm(
  data,
  outcome,
  unit,
  time,
  covariates = NULL,
  lags = 1L,
  time_effects = TRUE,
  conf_level = 0.95,
  control = list()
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

  Optional character vector of strictly exogenous time-varying regressor
  columns.

- lags:

  Number of lags \\p\\ of the outcome in the model.

- time_effects:

  If `TRUE` (default), include period dummies.

- conf_level:

  Confidence level for the reported intervals.

- control:

  Optional list of solver settings: `tol` (convergence tolerance,
  default `1e-10`), `maxit` (maximum Newton iterations per start,
  default `100`) and `start` (an optional starting vector for all
  coefficients, including time dummies).

## Value

An object of class `c("bcmm", "dpd_fit")`; see
[`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
for the common elements. `details` additionally reports whether the
solver converged to an admissible root (`valid_root`), whether the
equations appear to have no solution (`no_solution`), the number of
starting values tried and the within estimate (`fe`).

## Details

Let \\e\_{it}(\theta) = y\_{it} - \sum_l \alpha_l y\_{i,t-l} -
x\_{it}'\beta\\ and let a tilde denote deviations from unit means over
the \\T_i\\ observed periods of unit \\i\\. The moment functions are
\$\$m\_{\alpha_l, i}(\theta) = \sum_t y\_{i,t-l}\\\tilde e\_{it} +
\frac{b\_{i,l}(\alpha)}{T_i - 1} \sum_t \tilde e\_{it}^2, \qquad
m\_{\beta, i}(\theta) = \sum_t x\_{it}\\\tilde e\_{it},\$\$ where
\\b\_{i,l}(\alpha) = T_i^{-1} \sum\_{s,t:\\ s - t \ge l}
\psi\_{s-t-l}(\alpha)\\, the sum runs over the observed periods of the
unit, and \\\psi_j\\ are the impulse responses of the autoregressive
polynomial. For a balanced panel and \\p = 1\\ this is \\b_T(\alpha) =
T^{-1}\sum\_{t=0}^{T-2}\sum\_{s=0}^{t}\alpha^s\\ of the paper.
Expressing the correction through the observation pattern extends it to
unbalanced panels, including panels with gaps. Period dummies enter as
additional exogenous regressors.

The equations \\\sum_i m_i(\theta) = 0\\ are solved by Newton's method
with an analytical Jacobian, starting from the within estimator. Because
the correction is a polynomial in \\\alpha\\, the equations can have
several roots; a root is accepted only if the Jacobian is negative
definite (the second-order condition of the paper), and the search
restarts from a grid of starting values otherwise. The equations need
not have a solution in every sample either: with few units and periods,
or very persistent data, the corrected moment function may not cross
zero. When no admissible root is found the estimates are `NA` and the
`note` column says why.

Standard errors use the sandwich formula \\D^{-1} S D^{-1\prime}\\ with
\\D = \sum_i \nabla m_i\\ and \\S = \sum_i m_i m_i'\\, which is robust
to heteroskedasticity across units. The serial-correlation tests are
Arellano–Bond-type tests on the first-differenced residuals that account
for the estimation error through the influence function of the
estimator.

The estimator relies on serially uncorrelated errors with a constant
variance over time within each unit, and on strictly exogenous
covariates. It reproduces the output of the Stata command `xtdpdbc`
(fixed-effects version, `vce(robust)`) reported in Kripfganz and
Breitung (2022) for the Arellano–Bond data: coefficients and robust
standard errors to the four printed digits, for the first-order model
and for the second-order model with time effects on the unbalanced
panel. This is an independent implementation, not affiliated with or
endorsed by the authors of the estimator.

## Coming from Stata

`bcmm()` covers the fixed-effects estimator of `xtdpdbc`:

|  |  |
|----|----|
| `xtdpdbc` | `bcmm()` |
| `xtdpdbc y x1 x2, fe` | `bcmm(data, "y", unit, time, covariates = c("x1", "x2"), time_effects = FALSE)` |
| `lags(2)` | `lags = 2` |
| `teffects` | `time_effects = TRUE` |
| `vce(robust)` | the standard errors that are always reported |
| `from()` | `control = list(start = )` |
| `estat serial` | columns `ar1` and `ar2` of `$diagnostics` |

Two differences are worth knowing. Period dummies are included by
default here (`time_effects = TRUE`), whereas `xtdpdbc` adds them only
with `teffects`. And the panel is declared through the `unit` and `time`
arguments instead of `xtset`; lagged covariates (`L.x` in Stata) are
created beforehand with
[`panel_lags()`](https://takuma1102.github.io/gmmcompare/reference/panel_lags.md).
No constant is reported, because it is absorbed by the unit effects.

The serial-correlation tests follow this package's own derivation and
have not been compared with `estat serial`. The random-effects version
(`re`), the tests that come with it (`estat overid`, `estat hausman`)
and panel-corrected standard errors are not implemented.

## References

Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected
method of moments estimators for dynamic panel data models.
*Econometrics and Statistics*, 24, 116–132.
[doi:10.1016/j.ecosta.2021.07.001](https://doi.org/10.1016/j.ecosta.2021.07.001)

Kripfganz, S. and Breitung, J. (2022). Bias-corrected estimation of
linear dynamic panel data models. *Proceedings of the 2022 London Stata
Conference*.

## See also

[`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
for difference and system GMM, and
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
to run them next to this estimator.

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
fit <- bcmm(df, "y", "id", "t", covariates = "x")
fit
#> Bias-corrected method of moments (fixed effects)
#>   outcome: y | units: 150 | observations: 900
#> 
#>  term estimate std.error statistic p.value conf.low conf.high
#>  L1.y   0.4544    0.0271   16.7880  0.0000   0.4014    0.5075
#>     x   0.8985    0.0378   23.7430  0.0000   0.8244    0.9727
#> 
#> Serial correlation: AR(1) z = -7.715, p = 0.000 | AR(2) z = -0.592, p = 0.554

# the within estimate it corrects (true value: 0.5)
c(within = fit$details$fe[["L1.y"]], corrected = coef(fit)[["L1.y"]])
#>    within corrected 
#> 0.3330730 0.4544265 
```
