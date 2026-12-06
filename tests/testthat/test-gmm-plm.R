# The native GMM engine is checked against plm::pgmm(), which it should
# reproduce to numerical precision.

# plm::mtest() with a robust covariance matrix was corrected in plm 2.6-5;
# the serial-correlation tests are compared with later versions only.
mtest_fixed <- function() utils::packageVersion("plm") >= "2.6-5"

test_that("difference GMM reproduces plm::pgmm", {
  skip_if_not_installed("plm")
  suppressPackageStartupMessages(library(plm))   # pgmm() needs plm attached
  d <- abdata()
  tm <- c("L1.n", "w", "k")
  for (te in c(TRUE, FALSE)) for (cl in c(FALSE, TRUE)) {
    eff <- if (te) "twoways" else "individual"
    z1 <- plm::pgmm(n ~ lag(n, 1) + w + k | lag(n, 2:99), data = d,
                    index = c("firm", "year"), effect = eff,
                    model = "onestep", collapse = cl)
    z2 <- plm::pgmm(n ~ lag(n, 1) + w + k | lag(n, 2:99), data = d,
                    index = c("firm", "year"), effect = eff,
                    model = "twosteps", collapse = cl)
    f1 <- dpd_gmm(d, "n", "firm", "year", covariates = c("w", "k"),
                  collapse = cl, step = "one", time_effects = te)
    f2 <- dpd_gmm(d, "n", "firm", "year", covariates = c("w", "k"),
                  collapse = cl, step = "two", time_effects = te)

    expect_equal(slopes(f1, tm), unname(coef(z1)[1:3]), tolerance = 1e-8)
    expect_equal(ses(f1, tm), unname(sqrt(diag(plm::vcovHC(z1)))[1:3]),
                 tolerance = 1e-8)
    expect_equal(slopes(f2, tm), unname(coef(z2)[1:3]), tolerance = 1e-8)
    # Windmeijer-corrected standard errors
    expect_equal(ses(f2, tm), unname(sqrt(diag(plm::vcovHC(z2)))[1:3]),
                 tolerance = 1e-8)

    dg <- f2$diagnostics
    expect_equal(dg$hansen, unname(plm::sargan(z2)$statistic), tolerance = 1e-8)
    expect_equal(dg$hansen_df, unname(plm::sargan(z2)$parameter))
    expect_equal(dg$n_instruments, ncol(z2$W[[1]]))
    if (mtest_fixed()) {
      expect_equal(dg$ar1,
                   unname(plm::mtest(z2, 1, vcov = plm::vcovHC)$statistic),
                   tolerance = 1e-8)
      expect_equal(dg$ar2,
                   unname(plm::mtest(z2, 2, vcov = plm::vcovHC)$statistic),
                   tolerance = 1e-8)
      expect_equal(f1$diagnostics$ar2,
                   unname(plm::mtest(z1, 2, vcov = plm::vcovHC)$statistic),
                   tolerance = 1e-8)
    }
  }
})

test_that("system GMM reproduces plm::pgmm when covariates enter in levels", {
  skip_if_not_installed("plm")
  suppressPackageStartupMessages(library(plm))
  d <- abdata()
  tm <- c("L1.n", "w", "k")
  for (cl in c(FALSE, TRUE)) {
    z1 <- suppressWarnings(plm::pgmm(
      n ~ lag(n, 1) + w + k | lag(n, 2:99), data = d,
      index = c("firm", "year"), effect = "twoways", model = "onestep",
      collapse = cl, transformation = "ld"))
    z2 <- suppressWarnings(plm::pgmm(
      n ~ lag(n, 1) + w + k | lag(n, 2:99), data = d,
      index = c("firm", "year"), effect = "twoways", model = "twosteps",
      collapse = cl, transformation = "ld"))
    f1 <- dpd_gmm(d, "n", "firm", "year", covariates = c("w", "k"),
                  transformation = "system", collapse = cl, step = "one",
                  iv_level = "level")
    f2 <- dpd_gmm(d, "n", "firm", "year", covariates = c("w", "k"),
                  transformation = "system", collapse = cl, step = "two",
                  iv_level = "level")
    expect_equal(slopes(f1, tm), unname(coef(z1)[1:3]), tolerance = 1e-8)
    expect_equal(ses(f1, tm),
                 unname(sqrt(diag(suppressWarnings(plm::vcovHC(z1))))[1:3]),
                 tolerance = 1e-8)
    expect_equal(slopes(f2, tm), unname(coef(z2)[1:3]), tolerance = 1e-8)
    expect_equal(ses(f2, tm),
                 unname(sqrt(diag(suppressWarnings(plm::vcovHC(z2))))[1:3]),
                 tolerance = 1e-8)
    expect_equal(f2$diagnostics$hansen, unname(plm::sargan(z2)$statistic),
                 tolerance = 1e-7)
    expect_equal(f2$diagnostics$n_instruments, ncol(z2$W[[1]]))
    expect_equal(f2$diagnostics$n_obs, 891L)
  }
})

test_that("the Arellano-Bond (1991) employment equation is reproduced", {
  skip_if_not_installed("plm")
  # One-step robust difference GMM for the Arellano & Bond (1991) employment
  # equation, as printed for xtabond2 in Roodman (2009, Stata Journal 9(1),
  # section 3.3): n on two lags of n, w, L.w, k, L.k, L2.k, ys, L.ys, L2.ys
  # and year dummies; GMM-type instruments n dated t-2 and earlier.
  #   611 obs, 140 groups, 41 instruments
  #   L1.n .6862261 (.1445943)   L2.n -.0853582 (.0560155)
  #   w   -.6078208 (.1782055)   L1.w  .3926237 (.1679931)
  #   k    .3568456 (.0590203)
  #   AR(1) z = -3.60, AR(2) z = -0.52
  #   Sargan chi2(25) = 67.59, Hansen chi2(25) = 31.38 (p = 0.177)
  d <- panel_lags(abdata(), c("w", "k", "ys"), "firm", "year", k = 1:2)
  covs <- c("w", "L1.w", "k", "L1.k", "L2.k", "ys", "L1.ys", "L2.ys")
  f1 <- dpd_gmm(d, "n", "firm", "year", covariates = covs, lags = 2,
                step = "one")
  tm <- c("L1.n", "L2.n", "w", "L1.w", "k")
  expect_equal(slopes(f1, tm),
               c(0.6862261, -0.0853582, -0.6078208, 0.3926237, 0.3568456),
               tolerance = 1e-6)
  expect_equal(ses(f1, tm),
               c(0.1445943, 0.0560155, 0.1782055, 0.1679931, 0.0590203),
               tolerance = 1e-6)

  dg <- f1$diagnostics
  expect_equal(dg$n_obs, 611L)
  expect_equal(dg$n_units, 140L)
  expect_equal(dg$n_instruments, 41L)
  expect_equal(dg$hansen_df, 25L)
  expect_equal(round(dg$sargan, 2), 67.59)
  expect_equal(round(dg$hansen, 2), 31.38)
  expect_equal(round(dg$hansen_p, 3), 0.177)
  expect_equal(round(dg$ar1, 2), -3.60)
  expect_equal(round(dg$ar2, 2), -0.52)
  expect_equal(round(dg$ar2_p, 3), 0.606)
})
