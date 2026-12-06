# Package index

## Compare estimators

Run difference GMM, system GMM, their collapsed-instrument variants and
the bias-corrected method of moments on one panel, and put the results
in a single tidy schema, one regression table and one figure.

- [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
  : Compare difference GMM, system GMM, collapsed GMM and bias-corrected
  MM
- [`gmm_table()`](https://takuma1102.github.io/gmmcompare/reference/gmm_table.md)
  : Side-by-side regression table of a comparison
- [`autoplot(`*`<gmm_comparison>`*`)`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_comparison.md)
  [`autoplot(`*`<gmm_coef_tbl>`*`)`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_comparison.md)
  : Plot a comparison of dynamic panel estimators
- [`long_run()`](https://takuma1102.github.io/gmmcompare/reference/long_run.md)
  : Long-run effects and persistence

## Bias-corrected method of moments

The estimator of Breitung, Kripfganz and Hayakawa (2022), so far
available through Stata’s xtdpdbc; to our knowledge its first
implementation in R.

- [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
  : Bias-corrected method of moments for dynamic panel models

## Difference and system GMM

Arellano-Bond and Blundell-Bond estimators with full or collapsed
instruments.

- [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
  : Difference and system GMM for linear dynamic panel models

## Instrument sensitivity

Trace GMM estimates, instrument counts and the Hansen test over the
maximum instrument lag.

- [`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md)
  : Sensitivity of GMM estimates to the instrument lag depth
- [`autoplot(`*`<gmm_lag_sensitivity>`*`)`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_lag_sensitivity.md)
  : Plot the sensitivity of GMM estimates to the instrument lag depth

## Results from other software

Coerce external fits to the shared schema and add them to a comparison.

- [`as_gmm_coef()`](https://takuma1102.github.io/gmmcompare/reference/as_gmm_coef.md)
  : Coerce estimation results to the tidy coefficient table
- [`bind_gmm()`](https://takuma1102.github.io/gmmcompare/reference/bind_gmm.md)
  : Add external results to a comparison

## Data helpers

Simulate dynamic panels with known coefficients, and add within-unit
lags.

- [`sim_dpd()`](https://takuma1102.github.io/gmmcompare/reference/sim_dpd.md)
  : Simulate a linear dynamic panel with unit effects
- [`panel_lags()`](https://takuma1102.github.io/gmmcompare/reference/panel_lags.md)
  : Add within-unit lags of panel variables

## Package overview

- [`gmmcompare`](https://takuma1102.github.io/gmmcompare/reference/gmmcompare-package.md)
  [`gmmcompare-package`](https://takuma1102.github.io/gmmcompare/reference/gmmcompare-package.md)
  : gmmcompare: Compare GMM and bias-corrected estimators for dynamic
  panels
- [`reexports`](https://takuma1102.github.io/gmmcompare/reference/reexports.md)
  [`autoplot`](https://takuma1102.github.io/gmmcompare/reference/reexports.md)
  : Objects exported from other packages
