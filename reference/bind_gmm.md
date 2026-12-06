# Add external results to a comparison

Appends results that were not produced by
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
– for example a [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html)
fit, or coefficients copied from Stata – to an existing comparison, so
that they appear in the same table and figure.

## Usage

``` r
bind_gmm(x, ..., conf_level = NULL)
```

## Arguments

- x:

  A `gmm_comparison` from
  [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md).

- ...:

  Objects to add, each coerced with
  [`as_gmm_coef()`](https://takuma1102.github.io/gmmcompare/reference/as_gmm_coef.md).
  Named arguments use the name as the method label.

- conf_level:

  Confidence level used when coercing; defaults to the one of `x`.

## Value

The `gmm_comparison` `x` with additional rows in `coef` and
`diagnostics`. Specification tests are carried over from fits of this
package, filled in for `pgmm` objects (the Hansen test for two-step fits
only, as a one-step `pgmm` fit does not carry the two-step criterion)
and left `NA` for other external results.

## Examples

``` r
df <- sim_dpd(N = 100, T = 6, seed = 1)
cmp <- gmm_compare(df, "y", "id", "t", covariates = "x",
                   methods = c("DGMM-c", "BCMM"))
stata <- data.frame(term = c("L1.y", "x"), estimate = c(0.48, 1.02),
                    std.error = c(0.05, 0.04))
bind_gmm(cmp, "Stata xtdpdbc" = stata)
#> Dynamic panel estimator comparison
#>   outcome: y | units: 100 | periods: 6 (balanced) | lags: 1 | time effects: yes
#>   GMM: two-step, Windmeijer-corrected standard errors
#> 
#> term              OLS       FE   DGMM-c     BCMM  Stata xtdpdbc
#> ---------------------------------------------------------------
#> L1.y            0.687    0.338    0.490    0.492          0.480
#>               (0.018)  (0.039)  (0.117)  (0.045)        (0.050)
#> x               1.025    0.979    1.005    0.970          1.020
#>               (0.047)  (0.048)  (0.059)  (0.047)        (0.040)
#> ---------------------------------------------------------------
#> Observations      500      500      400      500               
#> Units             100      100      100      100               
#> Instruments                           9                        
#> Hansen J (p)                      0.112                        
#> AR(1) (p)                         0.001    0.000               
#> AR(2) (p)                         0.005    0.004               
```
