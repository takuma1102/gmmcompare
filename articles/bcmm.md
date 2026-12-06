# The bias-corrected method of moments in R

The bias-corrected method of moments of Breitung, Kripfganz and Hayakawa
(2022) estimates a linear dynamic panel model with unit effects,

``` math
y_{it} = \sum_{l=1}^{p} \alpha_l\, y_{i,t-l} + x_{it}'\beta + \delta_t + \mu_i + u_{it},
```

without instruments. Its reference implementation is the authors’ Stata
command `xtdpdbc` (Kripfganz and Breitung 2022).
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
is, to our knowledge, the first implementation of the estimator in R. It
is written from the paper in base R, is not affiliated with or endorsed
by the authors of the method, and reproduces the `xtdpdbc` output they
have published.

``` r

library(gmmcompare)
```

## What the estimator does

With few periods per unit, the within (fixed-effects) estimator of the
autoregressive coefficient is biased downwards (Nickell 1981), because
subtracting unit means makes the lagged outcome correlated with the
transformed error. The size of that correlation is known: it depends
only on the autoregressive coefficients, the number of periods and the
error variance. The bias-corrected method of moments subtracts it from
the first-order condition of the within estimator and solves the
corrected equations. The resulting moment conditions hold for any fixed
number of periods, so the estimator is consistent as the number of units
grows.

``` r

df <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, seed = 1)
fit <- bcmm(df, "y", "id", "t", covariates = "x")
fit
#> Bias-corrected method of moments (fixed effects)
#>   outcome: y | units: 200 | observations: 1200
#> 
#>  term estimate std.error statistic p.value conf.low conf.high
#>  L1.y   0.5833    0.0225   25.8878  0.0000   0.5391    0.6274
#>     x   0.9872    0.0296   33.4076  0.0000   0.9293    1.0451
#> 
#> Serial correlation: AR(1) z = -8.232, p = 0.000 | AR(2) z = -0.150, p = 0.881
```

The within estimate that was corrected is kept in the fit. The true
coefficient is 0.6:

``` r

c(within = fit$details$fe[["L1.y"]], corrected = coef(fit)[["L1.y"]])
#>    within corrected 
#> 0.4724341 0.5832652
```

Compared with the GMM estimators for the same model, the estimator

- uses no instruments, so there is no instrument count to choose and no
  weak- or many-instrument problem;
- makes no assumption about the initial observations, unlike system GMM;
- requires the covariates to be strictly exogenous and the errors to be
  serially uncorrelated, with a variance that is constant over time
  within a unit (it may differ across units).

Kripfganz and Breitung (2022) note that this fixed-effects version is
equivalent to the adjusted profile likelihood estimator of Dhaene and
Jochmans (2016) and, with a single lag of the outcome, to the iterative
bias-corrected estimator of Bun and Carree (2005).

## From `xtdpdbc` to `bcmm()`

[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
covers the fixed-effects estimator of `xtdpdbc`.

| `xtdpdbc` | [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md) |
|----|----|
| `xtset id t` | arguments `unit = "id"`, `time = "t"` |
| `xtdpdbc y x1 x2, fe` | `bcmm(data, "y", "id", "t", covariates = c("x1", "x2"), time_effects = FALSE)` |
| `lags(2)` | `lags = 2` |
| `teffects` | `time_effects = TRUE` |
| `vce(robust)` | the standard errors that are always reported |
| `from()` | `control = list(start = )` |
| `L.x` as a regressor | `panel_lags(data, "x", "id", "t")`, then `covariates = c("x", "L1.x")` |
| `estat serial` | columns `ar1` and `ar2` of `fit$diagnostics` |

One default differs:
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
includes period dummies unless `time_effects = FALSE`, whereas `xtdpdbc`
adds them only with `teffects`. No constant is reported, because it is
absorbed by the unit effects.

Kripfganz and Breitung (2022) print the `xtdpdbc` output for two
specifications on the Arellano and Bond (1991) employment data, which
ships with the `plm` package:

    xtdpdbc n w k, fe vce(robust)                     (891 observations)
    xtdpdbc n w k, fe vce(robust) lags(2) teffects    (751 observations)

``` r

data("EmplUK", package = "plm")
ab <- transform(EmplUK, n = log(emp), w = log(wage), k = log(capital))

b1 <- bcmm(ab, "n", "firm", "year", covariates = c("w", "k"),
           time_effects = FALSE)
b2 <- bcmm(ab, "n", "firm", "year", covariates = c("w", "k"), lags = 2)

side <- function(fit, coef, se) {
  ct <- as.data.frame(fit$coef_table)
  data.frame(term = ct$term, xtdpdbc = coef, xtdpdbc.se = se,
             bcmm = round(ct$estimate, 4), bcmm.se = round(ct$std.error, 4))
}
side(b1, c(0.7796, -0.4610, 0.2429), c(0.1171, 0.1117, 0.0580))
#>   term xtdpdbc xtdpdbc.se    bcmm bcmm.se
#> 1 L1.n  0.7796     0.1171  0.7796  0.1171
#> 2    w -0.4610     0.1117 -0.4610  0.1117
#> 3    k  0.2429     0.0580  0.2429  0.0580
side(b2, c(0.8497, -0.1058, -0.4105, 0.2569),
     c(0.1276, 0.1070, 0.1694, 0.0590))
#>   term xtdpdbc xtdpdbc.se    bcmm bcmm.se
#> 1 L1.n  0.8497     0.1276  0.8497  0.1276
#> 2 L2.n -0.1058     0.1070 -0.1058  0.1070
#> 3    w -0.4105     0.1694 -0.4105  0.1694
#> 4    k  0.2569     0.0590  0.2569  0.0590
c(b1$diagnostics$n_obs, b2$diagnostics$n_obs)
#> [1] 891 751
```

Coefficients and robust standard errors agree to the four printed digits
in both specifications. The same comparison is part of the package’s
test suite.

## Higher-order models and unbalanced panels

The correction is written in terms of the periods in which each unit is
observed, so the estimator handles unbalanced panels, including panels
with gaps inside a unit’s observation window. A second-order model on a
panel in which units enter and leave at different times and 5% of the
remaining observations are missing:

``` r

d2 <- sim_dpd(N = 300, T = 9, rho = c(0.5, -0.2), beta = 1,
              unbalanced = TRUE, seed = 4)
set.seed(1)
d2 <- d2[runif(nrow(d2)) > 0.05, ]
table(periods_observed = table(d2$id))
#> periods_observed
#>  3  4  5  6  7  8  9 
#>  1  1 27 79 76 58 58

bcmm(d2, "y", "id", "t", covariates = "x", lags = 2)
#> Bias-corrected method of moments (fixed effects)
#>   outcome: y | units: 288 | observations: 1394
#> 
#>  term estimate std.error statistic p.value conf.low conf.high
#>  L1.y   0.4873    0.0241   20.2080  0.0000   0.4401    0.5346
#>  L2.y  -0.1800    0.0230   -7.8212  0.0000  -0.2251   -0.1349
#>     x   0.9967    0.0330   30.1947  0.0000   0.9320    1.0614
#> 
#> Serial correlation: AR(1) z = -9.300, p = 0.000 | AR(2) z = -0.179, p = 0.858
```

The true coefficients are 0.5, -0.2 and 1.

## More than one solution

The corrected moment equations are polynomial in the autoregressive
coefficients and can have more than one solution.
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
accepts a solution only if the Jacobian of the moment equations is
negative definite there, the second-order condition of the paper, and
otherwise restarts from other starting values. A fit records how it
went:

``` r

alt <- bcmm(ab, "n", "firm", "year", covariates = c("w", "k"),
            time_effects = FALSE, control = list(start = c(0.99, 0, 0)))
alt$details[c("converged", "valid_root", "n_starts")]
#> $converged
#> [1] TRUE
#> 
#> $valid_root
#> [1] TRUE
#> 
#> $n_starts
#> [1] 2
rbind(default = coef(b1), "start at 0.99" = coef(alt))
#>                    L1.n          w         k
#> default       0.7795522 -0.4609534 0.2429138
#> start at 0.99 0.7795522 -0.4609534 0.2429138
```

Starting next to a unit root, the first attempt does not end at an
admissible solution; the second one, from the within estimator, does,
and it is the solution found by default. When no admissible solution
exists, which can happen with very persistent data and few periods, the
estimates are `NA` and the `note` column of the output says why.

## How much it matters

A small Monte Carlo experiment with 200 units and a true autoregressive
coefficient of 0.6 shows the bias of the within estimator shrinking only
slowly with the number of periods, while the corrected estimator is
centred on the truth already with four periods and its 95% confidence
intervals cover at about the nominal rate.

``` r

mc <- function(n_periods, reps = 200) {
  r <- vapply(seq_len(reps), function(i) {
    d <- sim_dpd(N = 200, T = n_periods, rho = 0.6, beta = 1, seed = 5000 + i)
    f <- bcmm(d, "y", "id", "t", covariates = "x")
    ct <- as.data.frame(f$coef_table)[1, ]
    c(f$details$fe[["L1.y"]], ct$estimate,
      ct$conf.low <= 0.6 && ct$conf.high >= 0.6)
  }, numeric(3))
  c(periods = n_periods, bias_within = mean(r[1, ]) - 0.6,
    bias_bcmm = mean(r[2, ]) - 0.6, coverage_bcmm = mean(r[3, ]))
}
round(t(sapply(c(4, 6, 10), mc)), 3)
#>      periods bias_within bias_bcmm coverage_bcmm
#> [1,]       4      -0.274     0.002          0.95
#> [2,]       6      -0.149    -0.003          0.95
#> [3,]      10      -0.072     0.000          0.97
```

## Next to GMM

Whether strict exogeneity holds is an empirical question, and GMM can
relax it.
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
therefore runs the bias-corrected estimator next to difference and
system GMM on the same panel:

``` r

cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
cmp
#> Dynamic panel estimator comparison
#>   outcome: y | units: 200 | periods: 7 (balanced) | lags: 1 | time effects: yes
#>   GMM: two-step, Windmeijer-corrected standard errors
#> 
#> term              OLS       FE     DGMM   DGMM-c     SGMM   SGMM-c     BCMM
#> ---------------------------------------------------------------------------
#> L1.y            0.758    0.472    0.504    0.491    0.588    0.599    0.583
#>               (0.009)  (0.020)  (0.091)  (0.098)  (0.028)  (0.024)  (0.023)
#> x               0.994    0.986    0.998    1.005    1.012    1.034    0.987
#>               (0.028)  (0.029)  (0.047)  (0.049)  (0.040)  (0.037)  (0.030)
#> ---------------------------------------------------------------------------
#> Observations     1200     1200     1000     1000     1200     1200     1200
#> Units             200      200      200      200      200      200      200
#> Instruments                          21       11       28       14         
#> Hansen J (p)                      0.320    0.476    0.519    0.603         
#> AR(1) (p)                         0.000    0.000    0.000    0.000    0.000
#> AR(2) (p)                         0.797    0.782    0.902    0.932    0.881
```

``` r

autoplot(cmp, truth = attr(df, "truth"))
```

![](bcmm_files/figure-html/compare-plot-1.png)

The article [Comparing dynamic panel estimators with
gmmcompare](https://takuma1102.github.io/gmmcompare/articles/gmmcompare.md)
goes through the comparison in detail.

## What is not implemented

- The random-effects version of the estimator (`xtdpdbc, re`) and the
  tests that come with it (`estat overid`, `estat hausman`).
- Panel-corrected standard errors for cross-sectionally correlated
  errors. The reported standard errors are the cluster-robust sandwich,
  without a small-sample factor.
- Predetermined or endogenous covariates, which the estimator does not
  allow. Use
  [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
  for those.

The serial-correlation tests in `fit$diagnostics` are Arellano–Bond-type
tests on the first-differenced residuals. They follow this package’s own
derivation and have not been compared with `estat serial`.

## References

Arellano, M. and Bond, S. (1991). Some tests of specification for panel
data: Monte Carlo evidence and an application to employment equations.
*Review of Economic Studies*, 58(2), 277–297.

Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected
method of moments estimators for dynamic panel data models.
*Econometrics and Statistics*, 24, 116–132.

Bun, M. J. G. and Carree, M. A. (2005). Bias-corrected estimation in
dynamic panel data models. *Journal of Business & Economic Statistics*,
23(2), 200–210.

Dhaene, G. and Jochmans, K. (2016). Likelihood inference in an
autoregression with fixed effects. *Econometric Theory*, 32(5),
1178–1215.

Kripfganz, S. and Breitung, J. (2022). Bias-corrected estimation of
linear dynamic panel data models. *Proceedings of the 2022 London Stata
Conference*.

Nickell, S. (1981). Biases in dynamic models with fixed effects.
*Econometrica*, 49(6), 1417–1426.
