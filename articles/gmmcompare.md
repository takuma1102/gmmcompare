# Comparing dynamic panel estimators with gmmcompare

## The problem

You have a panel with many units and few periods, and a model in which
the outcome depends on its own past:

``` math
y_{it} = \alpha\, y_{i,t-1} + x_{it}'\beta + \delta_t + \mu_i + u_{it}.
```

With unit effects $`\mu_i`$ the usual estimators are biased – pooled OLS
upwards, the within (fixed-effects) estimator downwards – so applied
work turns to difference GMM, system GMM, their collapsed-instrument
variants or, more recently, the bias-corrected method of moments of
Breitung, Kripfganz and Hayakawa (2022). These estimators rest on
different assumptions and can give different answers, and each lives in
its own function or program with its own data format and output.
Comparing them on the *same* data means re-specifying the model several
times and reconciling the results by hand.

`gmmcompare` does that reconciliation. You pass one long data frame; you
get back one tidy table, one regression table and one figure.

It also fills a gap. The bias-corrected method of moments has so far
been available through the authors’ Stata command `xtdpdbc`;
[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
is, to our knowledge, its first implementation in R, and it reproduces
the `xtdpdbc` output published by Kripfganz and Breitung (2022). It is
used here as one estimator among several, but it can just as well be
called on its own (see [The individual
estimators](#the-individual-estimators) below).

``` r

library(gmmcompare)
```

## A simulated panel

[`sim_dpd()`](https://takuma1102.github.io/gmmcompare/reference/sim_dpd.md)
draws from the model above with a covariate that is correlated with the
unit effects, so we know the truth.

``` r

df <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, seed = 1)
head(df)
#>   id t          y           x
#> 1  1 1 -1.2163572 -0.94463954
#> 2  1 2 -0.5817628  0.42374800
#> 3  1 3 -1.3694981  0.22917793
#> 4  1 4 -2.8861694 -0.05505573
#> 5  1 5 -2.7339172  0.63179995
#> 6  1 6 -1.7914395  0.10582362
attr(df, "truth")
#> L1.y    x 
#>  0.6  1.0
```

## One call, one table

``` r

cmp <- gmm_compare(df, outcome = "y", unit = "id", time = "t",
                   covariates = "x")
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

By default the comparison runs

- `DGMM`, `DGMM-c`: difference GMM (Arellano and Bond 1991) with the
  full and the collapsed instrument set;
- `SGMM`, `SGMM-c`: system GMM (Arellano and Bover 1995; Blundell and
  Bond
  1998. with the full and the collapsed instrument set;
- `BCMM`: the bias-corrected method of moments (Breitung, Kripfganz and
  Hayakawa 2022);
- `OLS`, `FE`: pooled OLS and the within estimator, as reference points.

GMM is two-step with Windmeijer-corrected standard errors unless you ask
for `step = "one"`. Everything is also available in tidy form:

``` r

cmp$coef
#>  method term estimate std.error statistic p.value conf.low conf.high     engine
#>     OLS L1.y   0.7580    0.0085   88.9066  0.0000   0.7413    0.7747 gmmcompare
#>     OLS    x   0.9944    0.0281   35.4517  0.0000   0.9395    1.0494 gmmcompare
#>      FE L1.y   0.4724    0.0200   23.6547  0.0000   0.4333    0.5116 gmmcompare
#>      FE    x   0.9856    0.0291   33.8665  0.0000   0.9285    1.0426 gmmcompare
#>    DGMM L1.y   0.5036    0.0906    5.5564  0.0000   0.3260    0.6813 gmmcompare
#>    DGMM    x   0.9979    0.0471   21.1790  0.0000   0.9056    1.0903 gmmcompare
#>  DGMM-c L1.y   0.4908    0.0980    5.0089  0.0000   0.2987    0.6828 gmmcompare
#>  DGMM-c    x   1.0051    0.0485   20.7109  0.0000   0.9100    1.1002 gmmcompare
#>    SGMM L1.y   0.5877    0.0285   20.6229  0.0000   0.5319    0.6436 gmmcompare
#>    SGMM    x   1.0125    0.0398   25.4532  0.0000   0.9345    1.0904 gmmcompare
#>  SGMM-c L1.y   0.5994    0.0244   24.5956  0.0000   0.5517    0.6472 gmmcompare
#>  SGMM-c    x   1.0342    0.0366   28.2268  0.0000   0.9623    1.1060 gmmcompare
#>    BCMM L1.y   0.5833    0.0225   25.8878  0.0000   0.5391    0.6274 gmmcompare
#>    BCMM    x   0.9872    0.0296   33.4076  0.0000   0.9293    1.0451 gmmcompare
cmp$diagnostics[, c("method", "n_obs", "n_instruments", "hansen_p",
                    "ar1_p", "ar2_p")]
#>  method n_obs n_instruments hansen_p ar1_p ar2_p
#>     OLS  1200            NA                     
#>      FE  1200            NA                     
#>    DGMM  1000            21    0.320 0.000 0.797
#>  DGMM-c  1000            11    0.476 0.000 0.782
#>    SGMM  1200            28    0.519 0.000 0.902
#>  SGMM-c  1200            14    0.603 0.000 0.932
#>    BCMM  1200            NA          0.000 0.881
```

[`gmm_table()`](https://takuma1102.github.io/gmmcompare/reference/gmm_table.md)
returns the side-by-side table as a data frame, ready for
[`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html):

``` r

knitr::kable(gmm_table(cmp, stars = TRUE), align = "lrrrrrrr")
```

| term | OLS | FE | DGMM | DGMM-c | SGMM | SGMM-c | BCMM |
|:---|---:|---:|---:|---:|---:|---:|---:|
| L1.y | 0.758\*\*\* | 0.472\*\*\* | 0.504\*\*\* | 0.491\*\*\* | 0.588\*\*\* | 0.599\*\*\* | 0.583\*\*\* |
|  | (0.009) | (0.020) | (0.091) | (0.098) | (0.028) | (0.024) | (0.023) |
| x | 0.994\*\*\* | 0.986\*\*\* | 0.998\*\*\* | 1.005\*\*\* | 1.012\*\*\* | 1.034\*\*\* | 0.987\*\*\* |
|  | (0.028) | (0.029) | (0.047) | (0.049) | (0.040) | (0.037) | (0.030) |
| Observations | 1200 | 1200 | 1000 | 1000 | 1200 | 1200 | 1200 |
| Units | 200 | 200 | 200 | 200 | 200 | 200 | 200 |
| Instruments |  |  | 21 | 11 | 28 | 14 |  |
| Hansen J (p) |  |  | 0.320 | 0.476 | 0.519 | 0.603 |  |
| AR(1) (p) |  |  | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| AR(2) (p) |  |  | 0.797 | 0.782 | 0.902 | 0.932 | 0.881 |

## One figure

``` r

autoplot(cmp, truth = attr(df, "truth"))
```

![](gmmcompare_files/figure-html/forest-1.png)

The shaded band in the panel of the lagged outcome is the range between
the within and the pooled OLS estimate. Because those two are biased in
opposite directions, a credible estimate of $`\alpha`$ should fall
inside the band (Bond 2002) – a quick sanity check that needs no further
assumptions. The dashed line is the true value, which is known here only
because the data are simulated.

## What the estimators assume

All of the estimators below require serially uncorrelated errors
$`u_{it}`$. They differ in what else they need.

| Estimator | Idea | Additional assumptions | Typical weakness |
|----|----|----|----|
| Pooled OLS | levels, ignoring $`\mu_i`$ | no unit effects | biased upwards in $`\alpha`$ |
| Within (FE) | deviations from unit means | strictly exogenous covariates; many periods | Nickell bias of order $`1/T`$, downwards |
| Difference GMM | first differences, instrumented by lagged levels | none on the initial observations | weak instruments when the outcome is persistent; many instruments |
| System GMM | adds the level equation, instrumented by lagged differences | deviations of the initial observations from their long-run level are uncorrelated with $`\mu_i`$ (mean stationarity) | biased when that fails; even more instruments |
| Collapsed GMM | one instrument column per lag instead of per lag and period | as the uncollapsed version | less efficient asymptotically, but less finite-sample bias |
| Bias-corrected MM | corrects the first-order condition of the within estimator | strictly exogenous covariates; error variance constant over time within a unit | not robust to predetermined or endogenous covariates |

So there is no dominant choice: GMM can handle covariates that respond
to past shocks, while the bias-corrected estimator avoids instruments
(and the weak- and many-instrument problems that come with them) at the
price of strict exogeneity.

## Specification tests and instrument counts

``` r

autoplot(cmp, type = "diagnostics")
```

![](gmmcompare_files/figure-html/diag-1.png)

The first panel compares the number of instruments with the number of
units; the others show the p-values of the Hansen test of the
overidentifying restrictions and of the Arellano–Bond tests for serial
correlation in the differenced residuals. First-order correlation is
expected by construction; second-order correlation would invalidate the
instruments (and the bias correction). The bias-corrected estimator is
exactly identified, so it has no instrument count and no Hansen test.

## Long-run effects

The long-run effect of a covariate is $`\beta / (1 - \alpha)`$.
[`long_run()`](https://takuma1102.github.io/gmmcompare/reference/long_run.md)
computes it, and the persistence $`\alpha`$ itself, with delta-method
standard errors. Small differences in $`\hat\alpha`$ are magnified here.

``` r

long_run(cmp)[, c("method", "term", "estimate", "std.error")]
#>  method         term estimate std.error
#>     OLS  persistence   0.7580    0.0085
#>     OLS x (long-run)   4.1090    0.1029
#>      FE  persistence   0.4724    0.0200
#>      FE x (long-run)   1.8681    0.0982
#>    DGMM  persistence   0.5036    0.0906
#>    DGMM x (long-run)   2.0105    0.4302
#>  DGMM-c  persistence   0.4908    0.0980
#>  DGMM-c x (long-run)   1.9738    0.4484
#>    SGMM  persistence   0.5877    0.0285
#>    SGMM x (long-run)   2.4559    0.2201
#>  SGMM-c  persistence   0.5994    0.0244
#>  SGMM-c x (long-run)   2.5817    0.1991
#>    BCMM  persistence   0.5833    0.0225
#>    BCMM x (long-run)   2.3689    0.1554
autoplot(cmp, type = "longrun",
         truth = c("persistence" = 0.6, "x (long-run)" = 1 / (1 - 0.6)))
```

![](gmmcompare_files/figure-html/longrun-1.png)

## When the estimators disagree

Disagreement is informative, because the estimators fail under different
conditions.

**Initial conditions.** System GMM needs every unit to start close to
its own long-run level. With `burn = 0` the simulated units start at
zero instead:

``` r

df0 <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, burn = 0, seed = 1)
cmp0 <- gmm_compare(df0, "y", "id", "t", covariates = "x")
autoplot(cmp0, truth = attr(df0, "truth"))
```

![](gmmcompare_files/figure-html/init-1.png)

Difference GMM and the bias-corrected estimator make no assumption about
the initial observations and are unaffected; the additional moment
conditions of system GMM are invalid here.

**Predetermined covariates.** With `feedback != 0` the covariate
responds to last period’s shock, so it is predetermined rather than
strictly exogenous. Declaring it as such changes the GMM instrument set;
the within and bias-corrected estimators have no such option, and the
comparison says so in its notes.

``` r

df1 <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, feedback = 0.6, seed = 1)
cmp1 <- gmm_compare(df1, "y", "id", "t", covariates = "x",
                    predetermined = "x")
autoplot(cmp1, truth = attr(df1, "truth"))
```

![](gmmcompare_files/figure-html/predet-1.png)

``` r

cmp1$diagnostics[, c("method", "note")]
#>  method                           note
#>     OLS treats x as strictly exogenous
#>      FE treats x as strictly exogenous
#>    DGMM                               
#>  DGMM-c                               
#>    SGMM                               
#>  SGMM-c                               
#>    BCMM treats x as strictly exogenous
```

## Too many instruments?

The instrument count of the full GMM estimators grows quadratically in
the number of periods, which overfits the endogenous variables and
weakens the Hansen test (Roodman 2009).
[`gmm_lag_sensitivity()`](https://takuma1102.github.io/gmmcompare/reference/gmm_lag_sensitivity.md)
re-estimates the GMM variants for a range of maximum instrument lags:

``` r

sens <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
autoplot(sens)
```

![](gmmcompare_files/figure-html/sens-1.png)

Estimates that are stable across lag depths, and close to each other,
are reassuring. `autoplot(sens, x = "instruments")` puts the instrument
count on the horizontal axis instead.

## Real data: the Arellano–Bond employment equation

The UK firm panel of Arellano and Bond (1991) ships with the `plm`
package. A simple employment equation in logs:

``` r

data("EmplUK", package = "plm")
ab <- transform(EmplUK, n = log(emp), w = log(wage), k = log(capital))
cmp_ab <- gmm_compare(ab, "n", "firm", "year", covariates = c("w", "k"))
cmp_ab
#> Dynamic panel estimator comparison
#>   outcome: n | units: 140 | periods: 9 (unbalanced) | lags: 1 | time effects: yes
#>   GMM: two-step, Windmeijer-corrected standard errors
#> 
#> term              OLS       FE     DGMM   DGMM-c     SGMM   SGMM-c     BCMM
#> ---------------------------------------------------------------------------
#> L1.n            0.934    0.537    0.262    0.877    0.625    0.627    0.762
#>               (0.012)  (0.066)  (0.138)  (0.234)  (0.108)  (0.123)  (0.102)
#> w              -0.090   -0.424   -0.368   -0.459   -0.289   -0.440   -0.419
#>               (0.023)  (0.126)  (0.138)  (0.170)  (0.107)  (0.156)  (0.134)
#> k               0.060    0.329    0.284    0.191    0.269    0.282    0.228
#>               (0.012)  (0.047)  (0.061)  (0.065)  (0.070)  (0.058)  (0.053)
#> ---------------------------------------------------------------------------
#> Observations      891      891      751      751      891      891      891
#> Units             140      140      140      140      140      140      140
#> Instruments                          37       16       47       20         
#> Hansen J (p)                      0.050    0.244    0.012    0.549         
#> AR(1) (p)                         0.363    0.044    0.024    0.002    0.002
#> AR(2) (p)                         0.783    0.394    0.732    0.641    0.456
```

``` r

autoplot(cmp_ab)
```

![](gmmcompare_files/figure-html/ab-plot-1.png)

Here the estimators disagree substantially about the persistence of
employment, and the uncollapsed difference GMM estimate falls outside
the band spanned by the within and OLS estimates – the kind of pattern
this package is meant to surface.

Results obtained elsewhere can be added to the same table and figure
with
[`bind_gmm()`](https://takuma1102.github.io/gmmcompare/reference/bind_gmm.md).
For example, a [`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html)
fit of the collapsed difference GMM model (which the native engine
reproduces exactly):

``` r

library(plm)
z <- pgmm(n ~ lag(n, 1) + w + k | lag(n, 2:99), data = ab,
          index = c("firm", "year"), effect = "twoways",
          model = "twosteps", collapse = TRUE)
both <- bind_gmm(cmp_ab, "plm::pgmm" = z)
gmm_table(both)[, c("term", "DGMM-c", "plm::pgmm")]
#> term           DGMM-c  plm::pgmm
#> --------------------------------
#> L1.n            0.877      0.877
#>               (0.234)    (0.234)
#> w              -0.459     -0.459
#>               (0.170)    (0.170)
#> k               0.191      0.191
#>               (0.065)    (0.065)
#> Observations      751        751
#> Units             140        140
#> Instruments        16         16
#> Hansen J (p)    0.244      0.244
#> AR(1) (p)       0.044      0.044
#> AR(2) (p)       0.394      0.394
```

## The individual estimators

[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
is a thin layer over two estimators that can also be called directly and
give more detail.

[`bcmm()`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md) is
the bias-corrected method of moments. It starts from the within
estimator and solves the bias-corrected moment equations, so the within
estimate it corrects is kept alongside the result:

``` r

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
c(within = fit$details$fe[["L1.y"]], corrected = coef(fit)[["L1.y"]])
#>    within corrected 
#> 0.4724341 0.5832652
```

Users of `xtdpdbc` will find the corresponding Stata options in
[`?bcmm`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md).

[`dpd_gmm()`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
is difference or system GMM, and also reports the instrument blocks:

``` r

dpd_gmm(df, "y", "id", "t", covariates = "x",
        transformation = "system", collapse = TRUE)
#> System GMM (collapsed), two-step
#>   outcome: y | units: 200 | observations: 1200 | instruments: 14
#> 
#>  term estimate std.error statistic p.value conf.low conf.high
#>  L1.y   0.5994    0.0244   24.5956  0.0000   0.5517    0.6472
#>     x   1.0342    0.0366   28.2268  0.0000   0.9623    1.1060
#> 
#> Hansen J: chi2(6) = 4.550, p = 0.603 | Sargan: chi2(6) = 5.254, p = 0.512
#> Serial correlation: AR(1) z = -8.354, p = 0.000 | AR(2) z = -0.085, p = 0.932
#> Instrument columns:
#>   GMM (diff. eq.): lags of the outcome [5]
#>   GMM (level eq.): lagged differences of the outcome [1]
#>   IV (diff. eq.): differenced covariates [1]
#>   IV (level eq.): differenced covariates [1]
#>   IV (level eq.): constant and time dummies [6]
```

See [`?bcmm`](https://takuma1102.github.io/gmmcompare/reference/bcmm.md)
and
[`?dpd_gmm`](https://takuma1102.github.io/gmmcompare/reference/dpd_gmm.md)
for the exact moment conditions, the treatment of unbalanced panels and
the options (`maxlag`, `step`, `iv_level`, …).

## References

Arellano, M. and Bond, S. (1991). Some tests of specification for panel
data: Monte Carlo evidence and an application to employment equations.
*Review of Economic Studies*, 58(2), 277–297.

Arellano, M. and Bover, O. (1995). Another look at the instrumental
variable estimation of error-components models. *Journal of
Econometrics*, 68(1), 29–51.

Blundell, R. and Bond, S. (1998). Initial conditions and moment
restrictions in dynamic panel data models. *Journal of Econometrics*,
87(1), 115–143.

Bond, S. R. (2002). Dynamic panel data models: a guide to micro data
methods and practice. *Portuguese Economic Journal*, 1(2), 141–162.

Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected
method of moments estimators for dynamic panel data models.
*Econometrics and Statistics*, 24, 116–132.

Kripfganz, S. and Breitung, J. (2022). Bias-corrected estimation of
linear dynamic panel data models. *Proceedings of the 2022 London Stata
Conference*.

Roodman, D. (2009). A note on the theme of too many instruments. *Oxford
Bulletin of Economics and Statistics*, 71(1), 135–158.

Windmeijer, F. (2005). A finite sample correction for the variance of
linear efficient two-step GMM estimators. *Journal of Econometrics*,
126(1), 25–51.
