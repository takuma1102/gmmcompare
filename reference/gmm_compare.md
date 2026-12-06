# Compare difference GMM, system GMM, collapsed GMM and bias-corrected MM

Runs a set of estimators for the linear dynamic panel model \$\$y\_{it}
= \sum\_{l=1}^{p} \alpha_l y\_{i,t-l} + x\_{it}'\beta + \delta_t +
\mu_i + u\_{it}\$\$ on a single long panel and returns their
coefficients, standard errors and specification tests on a common tidy
schema, so the estimators can be compared side by side in one table
([`gmm_table()`](https://takuma1102.github.io/gmmcompare/reference/gmm_table.md))
and one figure
([`autoplot.gmm_comparison()`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_comparison.md)).

## Usage

``` r
gmm_compare(
  data,
  outcome,
  unit,
  time,
  covariates = NULL,
  predetermined = NULL,
  endogenous = NULL,
  lags = 1L,
  methods = c("DGMM", "DGMM-c", "SGMM", "SGMM-c", "BCMM"),
  exclude = NULL,
  reference = TRUE,
  time_effects = TRUE,
  step = c("two", "one"),
  maxlag = Inf,
  iv_level = c("diff", "level", "none"),
  conf_level = 0.95,
  verbose = FALSE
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

- methods:

  Character vector of methods to run; any of `"DGMM"`, `"DGMM-c"`,
  `"SGMM"`, `"SGMM-c"`, `"BCMM"`, `"OLS"` and `"FE"`.

- exclude:

  Optional character vector of methods to drop (after the defaults and
  `reference` are applied).

- reference:

  If `TRUE` (default), also run pooled OLS and the within estimator as
  reference points.

- time_effects:

  If `TRUE` (default), include period dummies.

- step:

  `"two"` (default) for the two-step estimator with Windmeijer-corrected
  standard errors, or `"one"` for the one-step estimator with
  cluster-robust standard errors.

- maxlag:

  Largest lag of the instrumenting variables used for the differenced
  equation (an integer of at least 2, or `Inf` for all available lags).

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

- verbose:

  If `TRUE`, print a message before each method runs.

## Value

An object of class `gmm_comparison`: a list with

- `coef`:

  the tidy coefficient table (class `gmm_coef_tbl`), one row per method
  and slope coefficient, with columns `method`, `term`, `estimate`,
  `std.error`, `statistic`, `p.value`, `conf.low`, `conf.high`, `engine`
  and `note`;

- `diagnostics`:

  one row per method (class `gmm_diag_tbl`): numbers of observations,
  units and instruments, the Hansen and Sargan tests of the
  overidentifying restrictions, and the tests for first- and
  second-order serial correlation in the differenced residuals;

- `fits`:

  the fitted `dpd_fit` objects by method;

- `spec`, `panel`:

  the model specification and panel dimensions.

## Details

The available methods are

|  |  |
|----|----|
| `methods` | Estimator |
| `"DGMM"` | difference GMM (Arellano–Bond), full instrument set |
| `"DGMM-c"` | difference GMM with collapsed instruments |
| `"SGMM"` | system GMM (Blundell–Bond), full instrument set |
| `"SGMM-c"` | system GMM with collapsed instruments |
| `"BCMM"` | bias-corrected method of moments (Breitung, Kripfganz and Hayakawa 2022) |
| `"OLS"` | pooled OLS in levels (reference) |
| `"FE"` | within / fixed-effects estimator (reference) |

All of them are computed natively by this package from the same reshaped
panel, with the same regressors and time effects; see
[`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
and
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
for the estimators themselves. Pooled OLS and the within estimator are
included as reference points because, with a positive autoregressive
coefficient, they are biased in opposite directions (upwards and
downwards respectively), so a credible estimate of the coefficient on
the lagged outcome is expected to lie between them (Bond 2002).

A method that fails (for example because the model is under-identified
for it) is reported with `NA` estimates and the error message in the
`note` column; the remaining methods still run.

The estimators use slightly different samples by construction:
difference GMM uses the first-differenced equation (one period fewer per
unit), while system GMM, BCMM, OLS and FE use the level equation. The
number of observations of each is reported in the diagnostics.

## References

Bond, S. R. (2002). Dynamic panel data models: a guide to micro data
methods and practice. *Portuguese Economic Journal*, 1(2), 141–162.
[doi:10.1007/s10258-002-0009-9](https://doi.org/10.1007/s10258-002-0009-9)

Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected
method of moments estimators for dynamic panel data models.
*Econometrics and Statistics*, 24, 116–132.
[doi:10.1016/j.ecosta.2021.07.001](https://doi.org/10.1016/j.ecosta.2021.07.001)

## See also

[`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md),
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md),
[`gmm_table()`](https://takuma1102.github.io/gmmcompare/reference/gmm_table.md),
[`autoplot.gmm_comparison()`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_comparison.md),
[`long_run()`](https://takuma1102.github.io/gmmcompare/reference/long_run.md),
[`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md)

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
cmp <- gmm_compare(df, outcome = "y", unit = "id", time = "t",
                   covariates = "x")
cmp
#> Dynamic panel estimator comparison
#>   outcome: y | units: 150 | periods: 7 (balanced) | lags: 1 | time effects: yes
#>   GMM: two-step, Windmeijer-corrected standard errors
#> 
#> term              OLS       FE     DGMM   DGMM-c     SGMM   SGMM-c     BCMM
#> ---------------------------------------------------------------------------
#> L1.y            0.698    0.333    0.457    0.464    0.504    0.524    0.454
#>               (0.014)  (0.024)  (0.064)  (0.059)  (0.034)  (0.034)  (0.027)
#> x               0.946    0.907    0.948    0.966    0.928    0.962    0.899
#>               (0.039)  (0.037)  (0.054)  (0.052)  (0.052)  (0.050)  (0.038)
#> ---------------------------------------------------------------------------
#> Observations      900      900      750      750      900      900      900
#> Units             150      150      150      150      150      150      150
#> Instruments                          21       11       28       14         
#> Hansen J (p)                      0.252    0.270    0.500    0.367         
#> AR(1) (p)                         0.000    0.000    0.000    0.000    0.000
#> AR(2) (p)                         0.604    0.634    0.683    0.753    0.554
cmp$coef
#>  method term estimate std.error statistic p.value conf.low conf.high     engine
#>     OLS L1.y   0.6976    0.0140   49.7465  0.0000   0.6701    0.7251 gmmcompare
#>     OLS    x   0.9455    0.0388   24.3392  0.0000   0.8694    1.0217 gmmcompare
#>      FE L1.y   0.3331    0.0242   13.7683  0.0000   0.2857    0.3805 gmmcompare
#>      FE    x   0.9067    0.0372   24.3492  0.0000   0.8337    0.9797 gmmcompare
#>    DGMM L1.y   0.4567    0.0641    7.1273  0.0000   0.3311    0.5823 gmmcompare
#>    DGMM    x   0.9480    0.0542   17.4788  0.0000   0.8417    1.0544 gmmcompare
#>  DGMM-c L1.y   0.4643    0.0589    7.8839  0.0000   0.3489    0.5797 gmmcompare
#>  DGMM-c    x   0.9664    0.0516   18.7387  0.0000   0.8653    1.0674 gmmcompare
#>    SGMM L1.y   0.5038    0.0338   14.9067  0.0000   0.4376    0.5701 gmmcompare
#>    SGMM    x   0.9279    0.0517   17.9384  0.0000   0.8265    1.0293 gmmcompare
#>  SGMM-c L1.y   0.5242    0.0341   15.3879  0.0000   0.4575    0.5910 gmmcompare
#>  SGMM-c    x   0.9622    0.0499   19.2646  0.0000   0.8643    1.0601 gmmcompare
#>    BCMM L1.y   0.4544    0.0271   16.7880  0.0000   0.4014    0.5075 gmmcompare
#>    BCMM    x   0.8985    0.0378   23.7430  0.0000   0.8244    0.9727 gmmcompare
cmp$diagnostics
#>  method                                        estimator n_obs n_units
#>     OLS                              Pooled OLS (levels)   900     150
#>      FE                 Within estimator (fixed effects)   900     150
#>    DGMM                         Difference GMM, two-step   750     150
#>  DGMM-c             Difference GMM (collapsed), two-step   750     150
#>    SGMM                             System GMM, two-step   900     150
#>  SGMM-c                 System GMM (collapsed), two-step   900     150
#>    BCMM Bias-corrected method of moments (fixed effects)   900     150
#>  n_instruments hansen hansen_df hansen_p sargan sargan_p    ar1 ar1_p    ar2
#>             NA               NA                                             
#>             NA               NA                                             
#>             21 17.079        14    0.252 20.902    0.104 -6.396 0.000 -0.518
#>             11  5.169         4    0.270  5.282    0.260 -6.876 0.000 -0.476
#>             28 19.339        20    0.500 34.715    0.022 -7.033 0.000 -0.409
#>             14  6.526         6    0.367  7.269    0.297 -7.383 0.000 -0.314
#>             NA               NA                          -7.715 0.000 -0.592
#>  ar2_p
#>       
#>       
#>  0.604
#>  0.634
#>  0.683
#>  0.753
#>  0.554
```
