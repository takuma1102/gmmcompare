# *gmmcompare*: compare dynamic panel GMM estimators with the first R implementation of the bias-corrected method of moments

`gmmcompare` is an R package for linear dynamic panel models with unit
effects,

    y[i,t] = a * y[i,t-1] + x[i,t]' b + time effect[t] + unit effect[i] + u[i,t].

It does two things.

**It brings the bias-corrected method of moments to R.**
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
implements the estimator of Breitung, Kripfganz & Hayakawa (2022), which
removes the Nickell bias of the within (fixed-effects) estimator without
instruments and without assumptions on the initial observations. Until
now the estimator has been available through the authors’ Stata command
[`xtdpdbc`](http://www.kripfganz.de/stata/xtdpdbc.md). To our knowledge
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md) is
its first implementation in R, and it reproduces the published `xtdpdbc`
output to the printed digits ([details
below](#the-bias-corrected-method-of-moments-in-r)).

**It puts the estimators applied researchers weigh against each other in
one table and one figure.**
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
runs, on the same panel,

- **difference GMM** (Arellano & Bond, 1991),
- **system GMM** (Arellano & Bover, 1995; Blundell & Bond, 1998),
- **collapsed GMM**: both of the above with collapsed instruments
  (Roodman, 2009),
- the **bias-corrected method of moments** (Breitung, Kripfganz &
  Hayakawa, 2022),
- with pooled OLS and the within (fixed-effects) estimator as reference
  points.

All estimators are implemented natively in base R (`ggplot2` is the only
dependency), on the same reshaped panel, with the same regressors and
time effects.

> **Note**: `gmmcompare` is an independent R package. Its bias-corrected
> method-of-moments estimator is not officially endorsed or maintained
> by the authors of the method (Breitung, Kripfganz & Hayakawa, 2022),
> whose official software is the Stata command
> [`xtdpdbc`](http://www.kripfganz.de/stata/xtdpdbc.md). Please cite the
> original papers when using the estimators. See [Citation](#citation).

Use `gmmcompare` when you want to:

- estimate the bias-corrected method of moments in R with
  [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md);
- run all of these estimators on one panel with
  [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md);
- get a tidy coefficient table, a side-by-side regression table and
  shared plots;
- see instrument counts, Hansen / Sargan tests and serial-correlation
  tests next to each other;
- check how sensitive the GMM estimates are to the number of instruments
  with
  [`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md).

> Note: all plots and tables shown in this README are based on a
> simulated sample dataset, and they are provided solely as examples of
> the output that can be created with this package.

## Installation

From GitHub:

``` r

# install.packages("pak")
pak::pak("takuma1102/gmmcompare")
```

Or from [R-universe](https://takuma1102.r-universe.dev/gmmcompare),
built automatically from the main branch:

``` r

install.packages("gmmcompare",
  repos = c("https://takuma1102.r-universe.dev", "https://cloud.r-project.org"))
```

## Quick start

``` r

library(gmmcompare)

# A simulated panel with known coefficients (0.6 on the lagged outcome, 1 on x).
df <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, seed = 1)

cmp <- gmm_compare(
  df,
  outcome = "y", unit = "id", time = "t",
  covariates = "x",
  # methods = c("DGMM", "DGMM-c", "SGMM", "SGMM-c", "BCMM"),  # the default
  # step    = "two",   # two-step GMM with Windmeijer-corrected SEs (default) or "one"
  # lags    = 1        # number of lags of the outcome
)

cmp
```

    Dynamic panel estimator comparison
      outcome: y | units: 200 | periods: 7 (balanced) | lags: 1 | time effects: yes
      GMM: two-step, Windmeijer-corrected standard errors

    term              OLS       FE     DGMM   DGMM-c     SGMM   SGMM-c     BCMM
    ---------------------------------------------------------------------------
    L1.y            0.758    0.472    0.504    0.491    0.588    0.599    0.583
                  (0.009)  (0.020)  (0.091)  (0.098)  (0.028)  (0.024)  (0.023)
    x               0.994    0.986    0.998    1.005    1.012    1.034    0.987
                  (0.028)  (0.029)  (0.047)  (0.049)  (0.040)  (0.037)  (0.030)
    ---------------------------------------------------------------------------
    Observations     1200     1200     1000     1000     1200     1200     1200
    Units             200      200      200      200      200      200      200
    Instruments                          21       11       28       14
    Hansen J (p)                      0.320    0.476    0.519    0.603
    AR(1) (p)                         0.000    0.000    0.000    0.000    0.000
    AR(2) (p)                         0.797    0.782    0.902    0.932    0.881

``` r

cmp$coef          # tidy coefficient table, one row per method and term
cmp$diagnostics   # observations, instruments, Hansen / Sargan / AR tests per method
gmm_table(cmp)    # the side-by-side table above as a data frame (e.g. for knitr::kable())

autoplot(cmp, truth = attr(df, "truth"))   # forest plot (see below)
```

![Forest plot of the coefficient estimates by
estimator](reference/figures/compare_forest.png)

The shaded band is the range between the within and the pooled OLS
estimate of the coefficient on the lagged outcome. These two are biased
in opposite directions, so a credible estimate should fall between them
(Bond, 2002). The dashed line is the true value, known here because the
data are simulated.

## The bias-corrected method of moments in R

[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
can be used on its own. The within estimator of a dynamic panel model is
biased downwards when the number of periods is small (the Nickell bias).
The bias-corrected method of moments removes that bias from the
estimating equation itself. It needs no instruments, so the weak- and
many-instrument problems of GMM do not arise, and it makes no assumption
on the initial observations. In return it requires strictly exogenous
covariates. When that requirement holds, the Monte Carlo experiments of
Breitung, Kripfganz & Hayakawa (2022) find it more efficient than the
popular GMM estimators, with correctly sized tests.

``` r

fit <- bcmm(df, "y", "id", "t", covariates = "x")
fit
```

    Bias-corrected method of moments (fixed effects)
      outcome: y | units: 200 | observations: 1200

     term estimate std.error statistic p.value conf.low conf.high
     L1.y   0.5833    0.0225   25.8878  0.0000   0.5391    0.6274
        x   0.9872    0.0296   33.4076  0.0000   0.9293    1.0451

    Serial correlation: AR(1) z = -8.232, p = 0.000 | AR(2) z = -0.150, p = 0.881

``` r

# the within estimate it corrects (true value: 0.6)
c(within = fit$details$fe[["L1.y"]], corrected = coef(fit)[["L1.y"]])
#>    within corrected
#> 0.4724341 0.5832652
```

**Coming from Stata.**
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
covers the fixed-effects estimator of `xtdpdbc`, for autoregressive
models of any order, with time effects and unbalanced panels (including
panels with gaps):

| Stata | R |
|----|----|
| `xtdpdbc n w k, fe vce(robust)` | `bcmm(ab, "n", "firm", "year", covariates = c("w", "k"), time_effects = FALSE)` |
| `xtdpdbc n w k, fe vce(robust) lags(2) teffects` | `bcmm(ab, "n", "firm", "year", covariates = c("w", "k"), lags = 2)` |

Here `ab` is the Arellano–Bond (1991) employment panel
([`plm::EmplUK`](https://rdrr.io/pkg/plm/man/EmplUK.html), with `n`, `w`
and `k` the logs of employment, wages and capital). On these data the
two calls return the coefficients and robust standard errors that
[Kripfganz & Breitung
(2022)](http://kripfganz.de/research/Kripfganz_Breitung_xtdpdbc.md)
print for `xtdpdbc`. For the first one:

|  | `xtdpdbc` (published) | [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md) |
|----|----|----|
| `L1.n` | 0.7796 (0.1171) | 0.7796 (0.1171) |
| `w` | -0.4610 (0.1117) | -0.4610 (0.1117) |
| `k` | 0.2429 (0.0580) | 0.2429 (0.0580) |

Note that
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
includes period dummies by default (`time_effects = TRUE`), whereas
`xtdpdbc` adds them only with `teffects`. The random-effects version of
the estimator and panel-corrected standard errors are not implemented.
The article [The bias-corrected method of moments in
R](https://takuma1102.github.io/gmmcompare/articles/bcmm.html) has the
full walk-through.

## Supported estimators

| Method | Estimator | Default? | Notes |
|----|----|----|----|
| `DGMM` | difference GMM | yes | first-differenced equation, lagged levels as instruments |
| `DGMM-c` | difference GMM, collapsed | yes | one instrument column per lag instead of per lag and period |
| `SGMM` | system GMM | yes | adds the level equation, lagged differences as instruments |
| `SGMM-c` | system GMM, collapsed | yes |  |
| `BCMM` | bias-corrected method of moments | yes | fixed-effects version; no instruments; strictly exogenous covariates |
| `OLS` | pooled OLS | yes (`reference = TRUE`) | reference: biased upwards |
| `FE` | within estimator | yes (`reference = TRUE`) | reference: biased downwards (Nickell bias) |

Common options: `lags` (autoregressive order), `time_effects`, `step`
(`"two"` with Windmeijer-corrected standard errors, or `"one"` with
cluster-robust ones), `maxlag` (deepest instrument lag), and
`predetermined` / `endogenous` to change how covariates are instrumented
in the GMM estimators. Unbalanced panels are supported by every
estimator.

A method that cannot be estimated is reported with `NA` and a note, and
the remaining methods still run.

## Overview: what gmmcompare can do

| Goal | Entry point | Output |
|----|----|----|
| Compare the estimators | [`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md) | `gmm_comparison` with tidy `coef` and `diagnostics` tables and the fits |
| Side-by-side regression table | [`gmm_table()`](https://takuma1102.github.io/gmmcompare/reference/gmm_table.md) | character data frame: estimates, standard errors, tests |
| Plot coefficients | `autoplot(cmp)` | forest plot, one panel per coefficient |
| Plot diagnostics | `autoplot(cmp, type = "diagnostics")` | instrument counts and test p-values |
| Long-run effects | [`long_run()`](https://takuma1102.github.io/gmmcompare/reference/long_run.md), `autoplot(cmp, type = "longrun")` | persistence and `b / (1 - a)` with delta-method SEs |
| Instrument sensitivity | [`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md) + [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html) | estimates over the maximum instrument lag |
| A single estimator | [`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md), [`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md) | `dpd_fit` with all coefficients, tests and instrument blocks |
| Add results from elsewhere | [`as_gmm_coef()`](https://takuma1102.github.io/gmmcompare/reference/as_gmm_coef.md), [`bind_gmm()`](https://takuma1102.github.io/gmmcompare/reference/bind_gmm.md) | e.g. a [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) fit or Stata coefficients in the same table and plot |
| Simulate | [`sim_dpd()`](https://takuma1102.github.io/gmmcompare/reference/sim_dpd.md) | dynamic panel with known coefficients |

## Diagnostics

``` r

autoplot(cmp, type = "diagnostics")
```

![Instrument counts and specification-test p-values by
estimator](reference/figures/diagnostics.png)

## Long-run effects

``` r

long_run(cmp)                      # persistence and long-run effects, delta-method SEs
autoplot(cmp, type = "longrun")
```

![Persistence and long-run effects by
estimator](reference/figures/long_run.png)

## Sensitivity to the instrument count

GMM estimates that move with the number of instruments are a warning
sign of instrument proliferation.
[`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md)
re-estimates the GMM variants over a range of maximum instrument lags,
with the bias-corrected estimate as a reference line.

``` r

sens <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
autoplot(sens)                      # or autoplot(sens, x = "instruments")
```

![GMM estimates over the maximum instrument
lag](reference/figures/lag_sensitivity.png)

## When the estimators disagree

The estimators rest on different assumptions, so a disagreement between
them is informative. System GMM, for example, requires the initial
observations to be close to each unit’s long-run level. When they are
not (`sim_dpd(burn = 0)`), system GMM is biased while difference GMM and
the bias-corrected estimator are not:

``` r

df0  <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, burn = 0, seed = 1)
cmp0 <- gmm_compare(df0, "y", "id", "t", covariates = "x")
autoplot(cmp0, truth = attr(df0, "truth"))
```

![Comparison under non-stationary initial
conditions](reference/figures/initial_conditions.png)

Conversely, the bias-corrected estimator requires strictly exogenous
covariates, whereas GMM can treat them as predetermined or endogenous
(`predetermined =`, `endogenous =`). The [Getting
started](https://takuma1102.github.io/gmmcompare/articles/gmmcompare.html)
article walks through both cases.

## How gmmcompare compares with other software

| Estimator | Stata | R |
|----|----|----|
| Difference and system GMM | `xtabond2`, `xtdpdgmm` | [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html), `pdynmc`, [`gmmcompare::dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md) |
| Bias-corrected method of moments | `xtdpdbc` | [`gmmcompare::bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md) (the only R implementation we are aware of) |

The estimators are written in base R and checked against reference
software in the package’s test suite:

- **Difference GMM** reproduces
  [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) to numerical
  precision (coefficients, one-step robust and Windmeijer-corrected
  two-step standard errors, Hansen statistic, serial-correlation tests),
  and the published `xtabond2` results for the Arellano–Bond (1991)
  employment equation.
- **System GMM** reproduces `plm::pgmm(transformation = "ld")` when
  `iv_level = "level"`. By default (`iv_level = "diff"`) strictly
  exogenous covariates instrument the level equation in first
  differences, which does not require them to be uncorrelated with the
  unit effects.
- **Bias-corrected method of moments** reproduces the `xtdpdbc` output
  published in Kripfganz & Breitung (2022) for the Arellano–Bond data
  (coefficients and robust standard errors to the four printed digits,
  including the second-order model with time effects on the unbalanced
  panel).

The details, with the code, are in the article [Validation against plm,
xtabond2 and
xtdpdbc](https://takuma1102.github.io/gmmcompare/articles/validation.html).

## More details

``` r

?gmm_compare
?dpd_gmm
?bcmm
?gmm_lag_sensitivity
?bind_gmm
```

A walk-through is in the [Getting
started](https://takuma1102.github.io/gmmcompare/articles/gmmcompare.html)
article,
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
has [its own
article](https://takuma1102.github.io/gmmcompare/articles/bcmm.html),
and every function is documented in the
[reference](https://takuma1102.github.io/gmmcompare/reference/index.html)
on the [package website](https://takuma1102.github.io/gmmcompare/).

## Status

Experimental. The output schema is intended to be stable. Only the
fixed-effects version of the bias-corrected estimator is implemented
(not the random-effects version or the panel-corrected standard errors
of `xtdpdbc`), and GMM uses the first-difference transformation (not
forward orthogonal deviations).

## Citation

If you use `gmmcompare`, please cite the package and the papers behind
the estimators you use:

- Arellano, M., & Bond, S. (1991). Some tests of specification for panel
  data: Monte Carlo evidence and an application to employment equations.
  *Review of Economic Studies*, 58(2), 277–297.
  [doi:10.2307/2297968](https://doi.org/10.2307/2297968).
- Arellano, M., & Bover, O. (1995). Another look at the instrumental
  variable estimation of error-components models. *Journal of
  Econometrics*, 68(1), 29–51.
  [doi:10.1016/0304-4076(94)01642-D](https://doi.org/10.1016/0304-4076(94)01642-D).
- Blundell, R., & Bond, S. (1998). Initial conditions and moment
  restrictions in dynamic panel data models. *Journal of Econometrics*,
  87(1), 115–143.
  [doi:10.1016/S0304-4076(98)00009-8](https://doi.org/10.1016/S0304-4076(98)00009-8).
- Breitung, J., Kripfganz, S., & Hayakawa, K. (2022). Bias-corrected
  method of moments estimators for dynamic panel data models.
  *Econometrics and Statistics*, 24, 116–132.
  [doi:10.1016/j.ecosta.2021.07.001](https://doi.org/10.1016/j.ecosta.2021.07.001).
- Roodman, D. (2009). A note on the theme of too many instruments.
  *Oxford Bulletin of Economics and Statistics*, 71(1), 135–158.
  [doi:10.1111/j.1468-0084.2008.00542.x](https://doi.org/10.1111/j.1468-0084.2008.00542.x).
- Windmeijer, F. (2005). A finite sample correction for the variance of
  linear efficient two-step GMM estimators. *Journal of Econometrics*,
  126(1), 25–51.
  [doi:10.1016/j.jeconom.2004.02.005](https://doi.org/10.1016/j.jeconom.2004.02.005).

``` r

citation("gmmcompare")
```
