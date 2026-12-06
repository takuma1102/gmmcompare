builds <- function(p) {
  testthat::expect_s3_class(p, "ggplot")
  testthat::expect_no_error(ggplot2::ggplot_build(p))
}

test_that("autoplot draws the three comparison views", {
  df <- sim_dpd(N = 100, T = 6, seed = 1)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
  builds(autoplot(cmp))
  builds(autoplot(cmp, truth = attr(df, "truth")))
  builds(autoplot(cmp, type = "diagnostics"))
  builds(autoplot(cmp, type = "longrun"))
  builds(autoplot(cmp, terms = "L1.y", methods = c("FE", "BCMM"), band = FALSE))
  builds(autoplot(cmp$coef))
  expect_error(autoplot(cmp, truth = c(0.5, 1)), "named numeric")
  expect_error(autoplot(cmp, methods = "none"), "No estimates")
})

test_that("rows follow the order of the comparison", {
  df <- sim_dpd(N = 100, T = 6, seed = 1)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
  p <- autoplot(cmp, type = "diagnostics")
  lim <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$limits
  expect_identical(rev(lim), c("Difference GMM", "Difference GMM (collapsed)",
                               "System GMM", "System GMM (collapsed)",
                               "Bias-corrected MM"))
})

test_that("the reference band needs both OLS and FE and a single lag", {
  df <- sim_dpd(N = 100, T = 7, rho = c(0.4, 0.1), seed = 1)
  cmp1 <- gmm_compare(sim_dpd(N = 100, T = 6, seed = 1), "y", "id", "t",
                      covariates = "x", methods = "BCMM")
  cmp2 <- gmm_compare(df, "y", "id", "t", covariates = "x", lags = 2,
                      methods = "BCMM")
  has_rect <- function(p) any(vapply(p$layers, function(l)
    inherits(l$geom, "GeomRect"), logical(1)))
  expect_true(has_rect(autoplot(cmp1)))
  expect_false(has_rect(autoplot(cmp1, band = FALSE)))
  expect_false(has_rect(autoplot(cmp1, methods = c("FE", "BCMM"))))
  expect_false(has_rect(autoplot(cmp2)))
  expect_true(has_rect(autoplot(cmp2, type = "longrun")))
})

test_that("plot() methods print without error", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  cmp <- gmm_compare(df, "y", "id", "t", methods = c("DGMM-c", "BCMM"))
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)
  expect_no_error(plot(cmp))
})
