# Add within-unit lags of panel variables

Appends lagged copies of one or more columns to a long panel, respecting
the unit and time structure: the lag of an observation is the value of
the same unit `k` periods earlier, and is `NA` when that period is not
observed. Use it to prepare lagged covariates (for example `L1.w`)
before passing them to
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md),
[`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
or
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md).

## Usage

``` r
panel_lags(data, vars, unit, time, k = 1L)
```

## Arguments

- data:

  A long-format data frame.

- vars:

  Character vector of numeric columns to lag.

- unit, time:

  Names of the unit and time identifier columns. `time` must be
  regularly spaced (see
  [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)).

- k:

  Integer vector of lag orders (positive integers).

## Value

`data` with additional columns named `L<k>.<var>`, in the original row
order.

## Examples

``` r
df <- sim_dpd(N = 5, T = 4, seed = 1)
panel_lags(df, "x", unit = "id", time = "t", k = 1:2)
#>    id t          y           x        L1.x        L2.x
#> 1   1 1  0.7980688  0.77824883          NA          NA
#> 2   1 2  1.1370781  0.02816733  0.77824883          NA
#> 3   1 3  1.6497153  1.34288497  0.02816733  0.77824883
#> 4   1 4  1.7407805  1.67666455  1.34288497  0.02816733
#> 5   2 1 -0.6759231  1.14690104          NA          NA
#> 6   2 2 -1.7646655 -1.01924846  1.14690104          NA
#> 7   2 3 -2.8569033 -1.18739489 -1.01924846  1.14690104
#> 8   2 4 -2.0581998 -0.56770778 -1.18739489 -1.01924846
#> 9   3 1 -5.9578324 -1.88905177          NA          NA
#> 10  3 2 -4.8842162 -1.50656675 -1.88905177          NA
#> 11  3 3 -2.7547474 -0.86773672 -1.50656675 -1.88905177
#> 12  3 4 -3.2371111 -1.55197874 -0.86773672 -1.50656675
#> 13  4 1  2.9925255  1.43358407          NA          NA
#> 14  4 2  5.0475688  2.69464610  1.43358407          NA
#> 15  4 3  7.8464652  3.42670087  2.69464610  1.43358407
#> 16  4 4  9.2530459  3.04831697  3.42670087  2.69464610
#> 17  5 1  1.7062987  0.48560937          NA          NA
#> 18  5 2  2.6258508  1.08895849  0.48560937          NA
#> 19  5 3  2.7236128  1.31145593  1.08895849  0.48560937
#> 20  5 4  0.5013555 -1.38130047  1.31145593  1.08895849
```
