test_that("as_gmm_coef coerces native fits and data frames", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  fit <- bcmm(df, "y", "id", "t", covariates = "x")
  tb <- as_gmm_coef(fit)
  expect_s3_class(tb, "gmm_coef_tbl")
  expect_identical(tb$method, c("BCMM", "BCMM"))
  expect_identical(as_gmm_coef(fit, method = "mine")$method, c("mine", "mine"))

  ext <- as_gmm_coef(data.frame(term = c("L1.y", "x"), estimate = c(0.5, 1),
                                std.error = c(0.1, 0.2)), method = "Stata")
  expect_s3_class(ext, "gmm_coef_tbl")
  expect_equal(ext$conf.low, c(0.5, 1) - stats::qnorm(0.975) * c(0.1, 0.2))
  expect_identical(ext$engine, c("external", "external"))
  expect_error(as_gmm_coef(data.frame(a = 1)), "term")
})

test_that("as_gmm_coef has a default method for coef()/vcov() objects", {
  fit <- stats::lm(mpg ~ wt + hp, data = mtcars)
  tb <- as_gmm_coef(fit, terms = c("wt", "hp"), rename = c(wt = "weight"))
  expect_identical(tb$term, c("weight", "hp"))
  expect_identical(tb$method, c("lm", "lm"))
  expect_equal(tb$estimate, unname(coef(fit)[c("wt", "hp")]))
  expect_error(as_gmm_coef(fit, terms = "zzz"), "not found")
  expect_error(as_gmm_coef(1:3), "Cannot coerce")
})

test_that("pgmm objects are coerced and bound with their diagnostics", {
  skip_if_not_installed("plm")
  suppressPackageStartupMessages(library(plm))   # pgmm() needs plm attached
  d <- abdata()
  z <- plm::pgmm(n ~ lag(n, 1) + w + k | lag(n, 2:99), data = d,
                 index = c("firm", "year"), effect = "twoways",
                 model = "twosteps", collapse = TRUE)
  tb <- as_gmm_coef(z)
  expect_identical(tb$term, c("L1.n", "w", "k"))
  expect_identical(unique(tb$method), "pgmm (difference)")
  expect_identical(unique(tb$engine), "plm")

  cmp <- gmm_compare(d, "n", "firm", "year", covariates = c("w", "k"),
                     methods = "DGMM-c", reference = FALSE)
  both <- bind_gmm(cmp, plm = z)
  expect_identical(unique(both$coef$method), c("DGMM-c", "plm"))
  a <- both$coef[both$coef$method == "DGMM-c", ]
  b <- both$coef[both$coef$method == "plm", ]
  expect_equal(a$estimate, b$estimate, tolerance = 1e-8)
  expect_equal(a$std.error, b$std.error, tolerance = 1e-8)
  dg <- both$diagnostics
  expect_equal(dg$hansen[1], dg$hansen[2], tolerance = 1e-8)
  expect_equal(dg$n_instruments[1], dg$n_instruments[2])
  expect_equal(dg$n_obs[1], dg$n_obs[2])
  expect_equal(dg$ar2[1], dg$ar2[2], tolerance = 1e-8)
  expect_s3_class(gmm_table(both), "gmm_table")
})

test_that("bind_gmm appends external rows and rejects duplicate labels", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x",
                     methods = "BCMM", reference = FALSE)
  ext <- data.frame(term = c("L1.y", "x"), estimate = c(0.48, 1.02),
                    std.error = c(0.05, 0.04))
  out <- bind_gmm(cmp, "Stata" = ext)
  expect_identical(unique(out$coef$method), c("BCMM", "Stata"))
  expect_equal(nrow(out$diagnostics), 2L)
  expect_true(is.na(out$diagnostics$hansen[2]))
  expect_identical(bind_gmm(cmp), cmp)
  expect_error(bind_gmm(cmp, "BCMM" = ext), "already present")
  expect_error(bind_gmm(df, ext), "gmm_comparison")
  # an external fit shows up in the plot
  expect_s3_class(autoplot(out), "ggplot")
})

test_that("plm names of several lags are translated", {
  tr <- gmmcompare:::.pgmm_terms
  expect_identical(
    tr(c("lag(n, 1)", "lag(n, 1:2)1", "lag(n, 1:2)2", "lag(w, 0:1)0",
         "lag(w, 0:1)1", "lag(k, c(1, 3))3", "k", "L0.z", "(Intercept)")),
    c("L1.n", "L1.n", "L2.n", "w", "L1.w", "L3.k", "k", "L0.z", "(Intercept)"))
})

test_that("a system pgmm fit lines up with the native estimator", {
  skip_if_not_installed("plm")
  suppressPackageStartupMessages(library(plm))
  d <- abdata()
  fit_plm <- function(model) suppressWarnings(plm::pgmm(
    n ~ lag(n, 1:2) + w + k | lag(n, 2:99), data = d,
    index = c("firm", "year"), effect = "twoways", model = model,
    transformation = "ld", collapse = TRUE))
  z2 <- fit_plm("twosteps")
  expect_identical(as_gmm_coef(z2)$term, c("L1.n", "L2.n", "w", "k"))

  cmp <- gmm_compare(d, "n", "firm", "year", covariates = c("w", "k"),
                     lags = 2, methods = "SGMM-c", reference = FALSE,
                     iv_level = "level")
  both <- bind_gmm(cmp, plm = z2)
  tab <- gmm_table(both, diagnostics = FALSE)
  expect_identical(tab$term[tab$term != ""], c("L1.n", "L2.n", "w", "k"))
  expect_equal(tab$plm, tab[["SGMM-c"]])
  dg <- both$diagnostics
  expect_equal(dg$n_obs, c(751L, 751L))          # level-equation observations
  expect_equal(dg$hansen[2], dg$hansen[1], tolerance = 1e-7)
  expect_match(dg$estimator[2], "system GMM, two-step")

  # a one-step fit has no Hansen statistic of the two-step criterion
  one <- bind_gmm(cmp, plm = fit_plm("onestep"))$diagnostics
  expect_true(is.na(one$hansen[2]) && is.na(one$hansen_p[2]))
  expect_equal(one$n_instruments[2], one$n_instruments[1])
})

test_that("methods of another comparison keep their diagnostics", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  a <- gmm_compare(df, "y", "id", "t", covariates = "x", methods = "BCMM")
  b <- gmm_compare(df, "y", "id", "t", covariates = "x", methods = "SGMM-c",
                   reference = FALSE)
  both <- bind_gmm(a, b)
  expect_identical(both$diagnostics$method, c("OLS", "FE", "BCMM", "SGMM-c"))
  expect_equal(both$diagnostics[4, ], b$diagnostics[1, ],
               ignore_attr = TRUE)
  fit <- dpd_gmm(df, "y", "id", "t", covariates = "x", maxlag = 3)
  one <- bind_gmm(a, "DGMM, 3 lags" = fit)
  expect_equal(one$diagnostics$n_instruments[4],
               fit$diagnostics$n_instruments)
  expect_identical(one$diagnostics$method[4], "DGMM, 3 lags")
})
