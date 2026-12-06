# Side-by-side regression table of a comparison

Arranges the results of
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
as a conventional regression table: one column per method, coefficient
estimates with standard errors in parentheses underneath, followed by
the sample sizes, the instrument count and the p-values of the
specification tests.

## Usage

``` r
gmm_table(x, digits = 3, stars = FALSE, diagnostics = TRUE)
```

## Arguments

- x:

  A `gmm_comparison` from
  [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md).

- digits:

  Number of decimal places.

- stars:

  If `TRUE`, append significance stars (`*` 10%, `**` 5%, `***` 1%,
  two-sided) to the estimates.

- diagnostics:

  If `TRUE` (default), append the diagnostics rows.

## Value

A character `data.frame` of class `gmm_table` whose first column `term`
holds the row labels and whose remaining columns are the methods. It can
be passed to
[`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) or written
to a file.

## Examples

``` r
df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
gmm_table(cmp, stars = TRUE)
#> term               OLS        FE      DGMM    DGMM-c      SGMM    SGMM-c      BCMM
#> ----------------------------------------------------------------------------------
#> L1.y          0.698***  0.333***  0.457***  0.464***  0.504***  0.524***  0.454***
#>                (0.014)   (0.024)   (0.064)   (0.059)   (0.034)   (0.034)   (0.027)
#> x             0.946***  0.907***  0.948***  0.966***  0.928***  0.962***  0.899***
#>                (0.039)   (0.037)   (0.054)   (0.052)   (0.052)   (0.050)   (0.038)
#> ----------------------------------------------------------------------------------
#> Observations       900       900       750       750       900       900       900
#> Units              150       150       150       150       150       150       150
#> Instruments                             21        11        28        14          
#> Hansen J (p)                         0.252     0.270     0.500     0.367          
#> AR(1) (p)                            0.000     0.000     0.000     0.000     0.000
#> AR(2) (p)                            0.604     0.634     0.683     0.753     0.554
```
