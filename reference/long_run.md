# Long-run effects and persistence

Computes, for each estimator, the sum of the autoregressive coefficients
(the persistence of the outcome) and the long-run effect of each
covariate, \\\beta_k / (1 - \sum_l \alpha_l)\\, with delta-method
standard errors.

## Usage

``` r
long_run(x, conf_level = NULL)
```

## Arguments

- x:

  A `gmm_comparison` from
  [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md),
  or a single fit from
  [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
  or
  [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md).

- conf_level:

  Confidence level; defaults to the one used for `x`.

## Value

A `gmm_coef_tbl` with one row per method and quantity. The term
`"persistence"` is the sum of the autoregressive coefficients; the terms
`"<covariate> (long-run)"` are the long-run effects.

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
long_run(cmp)   # the true long-run effect is 1 / (1 - 0.5) = 2
#>  method         term estimate std.error statistic p.value conf.low conf.high
#>     OLS  persistence   0.6976    0.0140   49.7465  0.0000   0.6701    0.7251
#>     OLS x (long-run)   3.1268    0.0993   31.4812  0.0000   2.9321    3.3214
#>      FE  persistence   0.3331    0.0242   13.7683  0.0000   0.2857    0.3805
#>      FE x (long-run)   1.3596    0.0789   17.2211  0.0000   1.2048    1.5143
#>    DGMM  persistence   0.4567    0.0641    7.1273  0.0000   0.3311    0.5823
#>    DGMM x (long-run)   1.7449    0.2467    7.0735  0.0000   1.2614    2.2284
#>  DGMM-c  persistence   0.4643    0.0589    7.8839  0.0000   0.3489    0.5797
#>  DGMM-c x (long-run)   1.8039    0.2383    7.5686  0.0000   1.3368    2.2711
#>    SGMM  persistence   0.5038    0.0338   14.9067  0.0000   0.4376    0.5701
#>    SGMM x (long-run)   1.8702    0.1680   11.1345  0.0000   1.5410    2.1994
#>  SGMM-c  persistence   0.5242    0.0341   15.3879  0.0000   0.4575    0.5910
#>  SGMM-c x (long-run)   2.0225    0.1878   10.7668  0.0000   1.6543    2.3906
#>    BCMM  persistence   0.4544    0.0271   16.7880  0.0000   0.4014    0.5075
#>    BCMM x (long-run)   1.6469    0.1076   15.3076  0.0000   1.4361    1.8578
#>      engine
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
#>  gmmcompare
```
