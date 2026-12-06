# gmmcompare 0.1.0

Initial release.

* `bcmm()` is, to our knowledge, the first R implementation of the
  bias-corrected method of moments (BCMM) of Breitung, Kripfganz and Hayakawa
  (2022), which has so far been available through the Stata command
  `xtdpdbc`. It implements the fixed-effects version for autoregressive models
  of any order, with time effects and unbalanced panels (including panels
  with gaps), and reproduces the `xtdpdbc` output published by Kripfganz and
  Breitung (2022) to the printed digits.
* `gmm_compare()` runs difference GMM, system GMM, their collapsed-instrument
  variants and BCMM on one long panel, with pooled OLS and the within
  estimator as reference points, and returns coefficients, standard errors
  and specification tests on a single tidy schema.
* `gmm_table()` arranges a comparison as a side-by-side regression table;
  `autoplot()` draws the coefficients (`type = "coef"`), the instrument counts
  and specification tests (`type = "diagnostics"`) and the persistence and
  long-run effects (`type = "longrun"`); `long_run()` returns the latter with
  delta-method standard errors.
* `dpd_gmm()` is the native difference / system GMM estimator: full or
  collapsed instruments, one-step robust or two-step Windmeijer-corrected
  standard errors, Hansen and Sargan tests, Arellano-Bond serial-correlation
  tests, strictly exogenous, predetermined and endogenous covariates, and
  unbalanced panels. It reproduces `plm::pgmm()` to numerical precision and
  the published `xtabond2` results for the Arellano-Bond employment equation.
* Fits from `dpd_gmm()` and `bcmm()` have `print()`, `summary()` (all
  parameters, including period dummies), `coef()`, `vcov()`, `nobs()` and
  `confint()` methods.
* `gmm_lag_sensitivity()` traces a GMM coefficient, the instrument count and
  the Hansen test over the maximum instrument lag.
* `as_gmm_coef()` and `bind_gmm()` add results from other software (for
  example `plm::pgmm()` fits or coefficients copied from Stata) to a
  comparison.
* `sim_dpd()` simulates dynamic panels with known coefficients, optionally
  with non-stationary initial conditions, predetermined covariates,
  heteroskedasticity and unbalancedness; `panel_lags()` adds within-unit lags.
