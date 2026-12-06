# Validation against plm, xtabond2 and xtdpdbc

`gmmcompare` implements its estimators natively instead of wrapping
other packages, so that all of them run on exactly the same reshaped
panel and report on the same schema. This article documents how the
native engines compare with established software. Everything below is
run when the site is built, and the same comparisons are part of the
package’s test suite.

``` r

library(gmmcompare)
library(plm)

data("EmplUK", package = "plm")   # Arellano and Bond (1991)
ab <- transform(EmplUK, n = log(emp), w = log(wage), k = log(capital),
                ys = log(output))
```

## Difference GMM and `plm::pgmm()`

For the same model and instruments, the native difference GMM engine and
[`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) agree to
numerical precision – coefficients, one-step robust and
Windmeijer-corrected two-step standard errors, the Hansen statistic and
the Arellano–Bond serial-correlation tests, with full and with collapsed
instruments.

``` r

gap <- function(collapse, step) {
  z <- pgmm(n ~ lag(n, 1) + w + k | lag(n, 2:99), data = ab,
            index = c("firm", "year"), effect = "twoways",
            model = if (step == "two") "twosteps" else "onestep",
            collapse = collapse)
  f <- dpd_gmm(ab, "n", "firm", "year", covariates = c("w", "k"),
               collapse = collapse, step = step)
  tm <- c("L1.n", "w", "k")
  c(coefficients = max(abs(coef(f)[tm] - coef(z)[1:3])),
    std.errors   = max(abs(sqrt(diag(vcov(f)))[tm] -
                             sqrt(diag(vcovHC(z)))[1:3])),
    # the Hansen statistic is the two-step criterion, so compare it there
    Hansen       = if (step == "two")
      abs(f$diagnostics$hansen - sargan(z)$statistic[[1]]) else NA,
    AR2          = abs(f$diagnostics$ar2 -
                         mtest(z, order = 2, vcov = vcovHC)$statistic[[1]]))
}
res <- rbind(
  "full, one-step"      = gap(FALSE, "one"),
  "full, two-step"      = gap(FALSE, "two"),
  "collapsed, one-step" = gap(TRUE, "one"),
  "collapsed, two-step" = gap(TRUE, "two"))
signif(res, 2)   # largest absolute differences
#>                     coefficients std.errors  Hansen     AR2
#> full, one-step           1.2e-14    3.2e-14      NA 7.0e-15
#> full, two-step           1.8e-13    3.5e-14 1.8e-11 9.2e-14
#> collapsed, one-step      3.5e-14    1.2e-14      NA 8.0e-15
#> collapsed, two-step      6.8e-14    1.4e-14 1.9e-13 6.9e-14
```

## The Arellano–Bond employment equation and `xtabond2`

Roodman (2009, section 3.3) prints the `xtabond2` output for the
one-step robust difference GMM estimate of the Arellano and Bond (1991)
employment equation: 611 observations, 140 groups, 41 instruments. The
same specification in `gmmcompare`:

``` r

abl <- panel_lags(ab, c("w", "k", "ys"), unit = "firm", time = "year", k = 1:2)
fit <- dpd_gmm(abl, "n", "firm", "year", lags = 2, step = "one",
               covariates = c("w", "L1.w", "k", "L1.k", "L2.k",
                              "ys", "L1.ys", "L2.ys"))

published <- data.frame(
  term = c("L1.n", "L2.n", "w", "L1.w", "k"),
  xtabond2    = c(0.6862261, -0.0853582, -0.6078208, 0.3926237, 0.3568456),
  xtabond2.se = c(0.1445943, 0.0560155, 0.1782055, 0.1679931, 0.0590203))
ours <- as.data.frame(fit$coef_table)[1:5, c("term", "estimate", "std.error")]
cbind(published, gmmcompare = ours$estimate, gmmcompare.se = ours$std.error)
#>   term   xtabond2 xtabond2.se  gmmcompare gmmcompare.se
#> 1 L1.n  0.6862261   0.1445943  0.68622590    0.14459405
#> 2 L2.n -0.0853582   0.0560155 -0.08535816    0.05601551
#> 3    w -0.6078208   0.1782055 -0.60782071    0.17820547
#> 4 L1.w  0.3926237   0.1679931  0.39262312    0.16799304
#> 5    k  0.3568456   0.0590203  0.35684556    0.05902029
```

``` r

d <- fit$diagnostics
data.frame(
  statistic  = c("observations", "instruments", "AR(1) z", "AR(2) z",
                 "Sargan chi2(25)", "Hansen chi2(25)"),
  xtabond2   = c(611, 41, -3.60, -0.52, 67.59, 31.38),
  gmmcompare = round(c(d$n_obs, d$n_instruments, d$ar1, d$ar2, d$sargan,
                       d$hansen), 2))
#>         statistic xtabond2 gmmcompare
#> 1    observations   611.00     611.00
#> 2     instruments    41.00      41.00
#> 3         AR(1) z    -3.60      -3.60
#> 4         AR(2) z    -0.52      -0.52
#> 5 Sargan chi2(25)    67.59      67.59
#> 6 Hansen chi2(25)    31.38      31.38
```

## System GMM and the level-equation instruments

System GMM adds the level equation. For strictly exogenous covariates
there is a choice of how they instrument that equation, and software
defaults differ:

- `iv_level = "level"` uses the covariates themselves. This is what
  [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) does, and it
  requires the covariates to be uncorrelated with the unit effects.
- `iv_level = "diff"`, the default of this package, uses their first
  differences, which only requires *changes* in the covariates to be
  uncorrelated with the unit effects – the same kind of assumption that
  system GMM makes for the outcome.
- `iv_level = "none"` uses the covariates in the differenced equation
  only.

With `iv_level = "level"` the native engine again matches
[`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html):

``` r

z <- suppressWarnings(
  pgmm(n ~ lag(n, 1) + w + k | lag(n, 2:99), data = ab,
       index = c("firm", "year"), effect = "twoways", model = "twosteps",
       transformation = "ld", collapse = TRUE))
f_level <- dpd_gmm(ab, "n", "firm", "year", covariates = c("w", "k"),
                   transformation = "system", collapse = TRUE,
                   iv_level = "level")
f_diff <- dpd_gmm(ab, "n", "firm", "year", covariates = c("w", "k"),
                  transformation = "system", collapse = TRUE)
tm <- c("L1.n", "w", "k")
round(rbind("plm::pgmm"            = coef(z)[1:3],
            'iv_level = "level"'   = coef(f_level)[tm],
            'iv_level = "diff"'    = coef(f_diff)[tm]), 4)
#>                    lag(n, 1)       w      k
#> plm::pgmm             0.6820 -0.1990 0.2707
#> iv_level = "level"    0.6820 -0.1990 0.2707
#> iv_level = "diff"     0.6268 -0.4405 0.2816
```

Two conventions are worth knowing when comparing system GMM output
across programs:

- The one-step weighting matrix is the “full” variant, which includes
  the covariances between the differenced and the level errors (the
  default of [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) for
  system GMM). It affects one-step estimates and, through the first-step
  residuals, the two-step estimates in finite samples.
- The serial-correlation tests are computed on the residuals of the
  differenced equation, and their variance uses the complete system
  residual vector in the term that accounts for the estimation error.
  [`plm::mtest()`](https://rdrr.io/pkg/plm/man/mtest.html) sets the
  level-equation residuals to zero in that term, so for system GMM the
  test statistics differ slightly from those of `plm` (they coincide for
  difference GMM).

## The bias-corrected method of moments and `xtdpdbc`

There is, to our knowledge, no other R implementation of the estimator
of Breitung, Kripfganz and Hayakawa (2022). The reference is the
authors’ Stata command `xtdpdbc`. Kripfganz and Breitung (2022) print
its output for the Arellano–Bond data for two fixed-effects
specifications with robust standard errors:

    xtdpdbc n w k, fe vce(robust)                     (891 observations)
    xtdpdbc n w k, fe vce(robust) lags(2) teffects    (751 observations)

``` r

b1 <- bcmm(ab, "n", "firm", "year", covariates = c("w", "k"),
           time_effects = FALSE)
b2 <- bcmm(ab, "n", "firm", "year", covariates = c("w", "k"), lags = 2,
           time_effects = TRUE)

side <- function(fit, coef, se) {
  ct <- as.data.frame(fit$coef_table)
  data.frame(term = ct$term, xtdpdbc = coef, xtdpdbc.se = se,
             gmmcompare = round(ct$estimate, 4),
             gmmcompare.se = round(ct$std.error, 4))
}
side(b1, c(0.7796, -0.4610, 0.2429), c(0.1171, 0.1117, 0.0580))
#>   term xtdpdbc xtdpdbc.se gmmcompare gmmcompare.se
#> 1 L1.n  0.7796     0.1171     0.7796        0.1171
#> 2    w -0.4610     0.1117    -0.4610        0.1117
#> 3    k  0.2429     0.0580     0.2429        0.0580
side(b2, c(0.8497, -0.1058, -0.4105, 0.2569),
     c(0.1276, 0.1070, 0.1694, 0.0590))
#>   term xtdpdbc xtdpdbc.se gmmcompare gmmcompare.se
#> 1 L1.n  0.8497     0.1276     0.8497        0.1276
#> 2 L2.n -0.1058     0.1070    -0.1058        0.1070
#> 3    w -0.4105     0.1694    -0.4105        0.1694
#> 4    k  0.2569     0.0590     0.2569        0.0590
c(b1$diagnostics$n_obs, b2$diagnostics$n_obs)
#> [1] 891 751
```

The second specification exercises the parts of the implementation that
go beyond the first-order balanced case of the paper’s main text: a
second lag, time effects, and an unbalanced panel. The standard errors
are the cluster-robust sandwich without a small-sample factor.

Only the fixed-effects version of the estimator is implemented. The
random-effects version, the panel-corrected standard errors for
cross-sectionally correlated errors and the Hausman-type tests of
`xtdpdbc` are not available. The article [The bias-corrected method of
moments in R](https://takuma1102.github.io/gmmcompare/articles/bcmm.md)
says more about the estimator and lists the
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
arguments that correspond to the `xtdpdbc` options.

## A small Monte Carlo experiment

Agreement with other software shows that the estimators are computed as
intended; a simulation shows what they deliver. Two designs with a true
autoregressive coefficient of 0.6 and 200 units observed for 6 periods:
one in which every unit has been running for a long time (`burn = 50`),
and one in which every unit starts away from its long-run level
(`burn = 0`), which violates the additional assumption of system GMM.

``` r

simulate <- function(burn, reps = 200) {
  out <- lapply(seq_len(reps), function(r) {
    df <- sim_dpd(N = 200, T = 6, rho = 0.6, beta = 1, burn = burn,
                  seed = 1000 + r)
    co <- as.data.frame(gmm_compare(df, "y", "id", "t", covariates = "x")$coef)
    co[co$term == "L1.y", ]
  })
  out <- do.call(rbind, out)
  out$method <- factor(out$method, levels = unique(out$method))
  data.frame(
    bias     = tapply(out$estimate - 0.6, out$method, mean),
    sd       = tapply(out$estimate, out$method, stats::sd),
    coverage = tapply(out$conf.low <= 0.6 & out$conf.high >= 0.6,
                      out$method, mean))
}
round(simulate(burn = 50), 3)
#>          bias    sd coverage
#> OLS     0.161 0.009    0.000
#> FE     -0.146 0.024    0.000
#> DGMM   -0.031 0.109    0.935
#> DGMM-c -0.020 0.123    0.935
#> SGMM    0.018 0.031    0.885
#> SGMM-c  0.006 0.033    0.945
#> BCMM    0.001 0.027    0.955
round(simulate(burn = 0), 3)
#>          bias    sd coverage
#> OLS     0.187 0.011    0.000
#> FE     -0.101 0.021    0.000
#> DGMM   -0.007 0.069    0.910
#> DGMM-c  0.002 0.109    0.920
#> SGMM    0.143 0.015    0.000
#> SGMM-c  0.120 0.017    0.000
#> BCMM    0.001 0.023    0.905
```

Pooled OLS and the within estimator are biased in opposite directions in
both designs. With stationary initial conditions the other estimators
are roughly centred on the truth – the bias-corrected estimator most
tightly, while system GMM with the full instrument set shows the small
upward bias and the under-coverage that the literature on instrument
proliferation warns about. Without stationary initial conditions, system
GMM is biased towards OLS, while difference GMM and the bias-corrected
estimator remain centred on the truth.

## References

Arellano, M. and Bond, S. (1991). Some tests of specification for panel
data: Monte Carlo evidence and an application to employment equations.
*Review of Economic Studies*, 58(2), 277–297.

Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected
method of moments estimators for dynamic panel data models.
*Econometrics and Statistics*, 24, 116–132.

Kripfganz, S. and Breitung, J. (2022). Bias-corrected estimation of
linear dynamic panel data models. *Proceedings of the 2022 London Stata
Conference*.

Roodman, D. (2009). How to do xtabond2: An introduction to difference
and system GMM in Stata. *Stata Journal*, 9(1), 86–136.
