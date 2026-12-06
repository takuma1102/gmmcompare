# gmmcompare: Compare GMM and bias-corrected estimators for dynamic panels

`gmmcompare` runs the standard estimators for linear dynamic panel
models with unit effects on the **same** data and puts them on one tidy
schema, one regression table and one plot: difference GMM (Arellano and
Bond 1991), system GMM (Arellano and Bover 1995; Blundell and Bond
1998), their collapsed-instrument variants (Roodman 2009), and the
bias-corrected method-of-moments estimator of Breitung, Kripfganz and
Hayakawa (2022), with pooled OLS and the within estimator as reference
points. All estimators are implemented natively.

## Details

[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
is, to our knowledge, the first R implementation of the bias-corrected
method of moments, which has so far been available through the Stata
command `xtdpdbc`. It reproduces the published `xtdpdbc` output and can
be used on its own.

Key functions:

- [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
  – run the estimators together.

- [`gmm_table()`](https://takuma1102.github.io/gmmcompare/reference/gmm_table.md),
  [`autoplot.gmm_comparison()`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_comparison.md)
  – side-by-side table and figures (coefficients, diagnostics, long-run
  effects).

- [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
  – the bias-corrected method of moments.

- [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
  – difference and system GMM.

- [`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md)
  – sensitivity to the instrument count.

- [`as_gmm_coef()`](https://takuma1102.github.io/gmmcompare/reference/as_gmm_coef.md),
  [`bind_gmm()`](https://takuma1102.github.io/gmmcompare/reference/bind_gmm.md)
  – add results from other software.

- [`sim_dpd()`](https://takuma1102.github.io/gmmcompare/reference/sim_dpd.md)
  – simulate dynamic panels with known coefficients.

The bias-corrected method-of-moments estimator is an independent
implementation and is not affiliated with or endorsed by the authors of
the method.

## References

Arellano, M. and Bond, S. (1991). Some tests of specification for panel
data: Monte Carlo evidence and an application to employment equations.
*Review of Economic Studies*, 58(2), 277–297.
[doi:10.2307/2297968](https://doi.org/10.2307/2297968)

Blundell, R. and Bond, S. (1998). Initial conditions and moment
restrictions in dynamic panel data models. *Journal of Econometrics*,
87(1), 115–143.
[doi:10.1016/S0304-4076(98)00009-8](https://doi.org/10.1016/S0304-4076%2898%2900009-8)

Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected
method of moments estimators for dynamic panel data models.
*Econometrics and Statistics*, 24, 116–132.
[doi:10.1016/j.ecosta.2021.07.001](https://doi.org/10.1016/j.ecosta.2021.07.001)

Roodman, D. (2009). A note on the theme of too many instruments. *Oxford
Bulletin of Economics and Statistics*, 71(1), 135–158.
[doi:10.1111/j.1468-0084.2008.00542.x](https://doi.org/10.1111/j.1468-0084.2008.00542.x)

## See also

Useful links:

- <https://github.com/takuma1102/gmmcompare>

- <https://takuma1102.github.io/gmmcompare/>

- Report bugs at <https://github.com/takuma1102/gmmcompare/issues>

## Author

**Maintainer**: Takuma Iwasaki <iwasakit@stanford.edu>
([ORCID](https://orcid.org/0009-0000-8782-4851)) \[copyright holder\]

Authors:

- Takuma Iwasaki <iwasakit@stanford.edu>
  ([ORCID](https://orcid.org/0009-0000-8782-4851)) \[copyright holder\]
