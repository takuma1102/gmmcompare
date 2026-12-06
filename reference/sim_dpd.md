# Simulate a linear dynamic panel with unit effects

Generates a long panel from \$\$y\_{it} = \sum\_{l=1}^{p} \rho_l
y\_{i,t-l} + \sum_k \beta_k x\_{k,it} + \mu_i + \delta_t + u\_{it},\$\$
\$\$x\_{k,it} = \phi\\ x\_{k,i,t-1} + \tau \mu_i + \gamma u\_{i,t-1} +
v\_{k,it},\$\$ so the covariates are correlated with the unit effects
(through `x_fe`) and the true coefficients are known. With
`feedback = 0` the covariates are strictly exogenous; `feedback != 0`
makes them predetermined.

## Usage

``` r
sim_dpd(
  N = 200,
  T = 8,
  rho = 0.5,
  beta = 1,
  x_rho = 0.5,
  x_fe = 0.5,
  feedback = 0,
  sigma_mu = 1,
  sigma_u = 1,
  sigma_time = 0.3,
  hetero = FALSE,
  burn = 50L,
  unbalanced = FALSE,
  seed = NULL
)
```

## Arguments

- N:

  Number of units.

- T:

  Number of observed periods per unit.

- rho:

  Autoregressive coefficient(s) of the outcome; a vector gives a
  higher-order model.

- beta:

  Coefficient(s) of the covariates; `NULL` or a zero-length vector gives
  a pure autoregression. One covariate is named `x`, several are named
  `x1`, `x2`, ...

- x_rho:

  Autoregressive coefficient \\\phi\\ of the covariates.

- x_fe:

  Loading \\\tau\\ of the unit effect on the covariates.

- feedback:

  Effect \\\gamma\\ of the lagged outcome error on the covariates.

- sigma_mu, sigma_u:

  Standard deviations of the unit effects and of the idiosyncratic
  errors.

- sigma_time:

  Standard deviation of the common time effects \\\delta_t\\.

- hetero:

  If `TRUE`, the error variance differs across units (\\\sigma_i^2 =
  \sigma_u^2 \cdot U(0.5, 1.5)\\).

- burn:

  Number of pre-sample periods (see Details).

- unbalanced:

  If `TRUE`, each unit is observed over a random contiguous window of at
  least `ceiling(2 * T / 3)` periods.

- seed:

  Optional RNG seed; the global RNG state is restored afterwards.

## Value

A long `data.frame` with columns `id`, `t`, `y` and the covariate(s).
The true coefficients are stored in `attr(., "truth")`, a named vector
using the term names of
[`gmm_compare()`](https://takuma1102.github.io/gmmcompare/reference/gmm_compare.md)
(`L1.y`, ..., `x`), which can be passed to the `truth` argument of
[`autoplot.gmm_comparison()`](https://takuma1102.github.io/gmmcompare/reference/autoplot.gmm_comparison.md).

## Details

The process runs for `burn` pre-sample periods before the `T` observed
ones. A long burn-in puts every unit close to its stationary
distribution, which is what the additional moment conditions of system
GMM require. With `burn = 0` every unit starts at zero, away from its
own long-run level, so the initial deviations from the long-run level
are correlated with the unit effects and system GMM is no longer
consistent, while difference GMM and the bias-corrected method of
moments are unaffected.

## Examples

``` r
df <- sim_dpd(N = 100, T = 6, rho = 0.6, beta = 1, seed = 42)
head(df)
#>   id t        y         x
#> 1  1 1 7.407323 0.3579201
#> 2  1 2 6.501155 1.4404289
#> 3  1 3 7.151428 2.2520065
#> 4  1 4 9.654946 2.2788365
#> 5  1 5 8.867414 1.4432920
#> 6  1 6 6.733399 1.0108193
attr(df, "truth")
#> L1.y    x 
#>  0.6  1.0 
```
