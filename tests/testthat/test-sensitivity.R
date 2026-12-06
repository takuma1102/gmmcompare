test_that("gmm_lag_sensitivity traces estimates over the lag depth", {
  df <- sim_dpd(N = 120, T = 7, seed = 2)
  s <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
  expect_s3_class(s, "gmm_lag_sensitivity")
  expect_setequal(s$method, c("DGMM", "DGMM-c", "SGMM", "SGMM-c"))
  expect_setequal(s$maxlag, 2:6)
  expect_true(all(s$term == "L1.y"))
  ref <- attr(s, "reference")
  expect_setequal(ref$method, c("OLS", "FE", "BCMM"))
  expect_equal(attr(s, "n_units"), 120L)
  # instrument counts are non-decreasing in the lag depth
  for (m in unique(s$method)) {
    ni <- s$n_instruments[s$method == m]
    expect_true(all(diff(ni) >= 0))
  }
  # the deepest setting equals the unrestricted estimator
  full <- dpd_gmm(df, "y", "id", "t", covariates = "x")
  expect_equal(s$estimate[s$method == "DGMM" & s$maxlag == 6],
               coef(full)[["L1.y"]])
  expect_output(print(s), "reference")
})

test_that("sensitivity plots build for both axes and for a single depth", {
  df <- sim_dpd(N = 100, T = 6, seed = 3)
  s <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x",
                           methods = c("DGMM-c", "SGMM-c"), term = "x")
  expect_true(all(s$term == "x"))
  expect_no_error(ggplot2::ggplot_build(autoplot(s)))
  expect_no_error(ggplot2::ggplot_build(autoplot(s, x = "instruments")))
  s1 <- gmm_lag_sensitivity(df, "y", "id", "t", maxlags = 3, methods = "SGMM")
  expect_equal(nrow(s1), 1L)
  expect_no_error(ggplot2::ggplot_build(autoplot(s1, band = FALSE)))
  expect_error(gmm_lag_sensitivity(df, "y", "id", "t", methods = "BCMM"),
               "GMM variants")
  expect_error(gmm_lag_sensitivity(df, "y", "id", "t", term = "zz"), "term")
  expect_error(gmm_lag_sensitivity(df, "y", "id", "t", maxlags = 1), "maxlags")
})
