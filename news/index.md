# Changelog

## gmmcompare 0.1.0

Initial release.

- [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
  is, to our knowledge, the first R implementation of the bias-corrected
  method of moments (BCMM) of Breitung, Kripfganz and Hayakawa (2022),
  which has so far been available through the Stata command `xtdpdbc`.
  It implements the fixed-effects version for autoregressive models of
  any order, with time effects and unbalanced panels (including panels
  with gaps), and reproduces the `xtdpdbc` output published by Kripfganz
  and Breitung (2022) to the printed digits.
- [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
  runs difference GMM, system GMM, their collapsed-instrument variants
  and BCMM on one long panel, with pooled OLS and the within estimator
  as reference points, and returns coefficients, standard errors and
  specification tests on a single tidy schema.
- [`gmm_table()`](https://takuma1102.github.io/gmmcompare/reference/gmm_table.md)
  arranges a comparison as a side-by-side regression table;
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws the coefficients (`type = "coef"`), the instrument counts and
  specification tests (`type = "diagnostics"`) and the persistence and
  long-run effects (`type = "longrun"`);
  [`long_run()`](https://takuma1102.github.io/gmmcompare/reference/long_run.md)
  returns the latter with delta-method standard errors.
- [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
  is the native difference / system GMM estimator: full or collapsed
  instruments, one-step robust or two-step Windmeijer-corrected standard
  errors, Hansen and Sargan tests, Arellano-Bond serial-correlation
  tests, strictly exogenous, predetermined and endogenous covariates,
  and unbalanced panels. It reproduces
  [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) to numerical
  precision and the published `xtabond2` results for the Arellano-Bond
  employment equation.
- Fits from
  [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
  and
  [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
  have [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) (all parameters,
  including period dummies),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) methods.
- [`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md)
  traces a GMM coefficient, the instrument count and the Hansen test
  over the maximum instrument lag.
- [`as_gmm_coef()`](https://takuma1102.github.io/gmmcompare/reference/as_gmm_coef.md)
  and
  [`bind_gmm()`](https://takuma1102.github.io/gmmcompare/reference/bind_gmm.md)
  add results from other software (for example
  [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) fits or
  coefficients copied from Stata) to a comparison.
- [`sim_dpd()`](https://takuma1102.github.io/gmmcompare/reference/sim_dpd.md)
  simulates dynamic panels with known coefficients, optionally with
  non-stationary initial conditions, predetermined covariates,
  heteroskedasticity and unbalancedness;
  [`panel_lags()`](https://takuma1102.github.io/gmmcompare/reference/panel_lags.md)
  adds within-unit lags.
