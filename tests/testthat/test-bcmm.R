test_that("bcmm reproduces the published xtdpdbc output", {
  skip_if_not_installed("plm")
  # Kripfganz & Breitung (2022), "Bias-corrected estimation of linear dynamic
  # panel data models", London Stata Conference:
  #   xtdpdbc n w k, fe vce(robust)                  (891 obs, 140 groups)
  #   xtdpdbc n w k, fe vce(robust) lags(2) teffects (751 obs)
  # The published output has four decimals; all of them are reproduced.
  d <- abdata()
  f1 <- bcmm(d, "n", "firm", "year", covariates = c("w", "k"),
             time_effects = FALSE)
  tm <- c("L1.n", "w", "k")
  expect_equal(round(slopes(f1, tm), 4), c(0.7796, -0.4610, 0.2429))
  expect_equal(round(ses(f1, tm), 4), c(0.1171, 0.1117, 0.0580))
  expect_equal(f1$diagnostics$n_obs, 891L)
  expect_equal(f1$diagnostics$n_units, 140L)
  expect_true(f1$details$valid_root)

  f2 <- bcmm(d, "n", "firm", "year", covariates = c("w", "k"), lags = 2,
             time_effects = TRUE)
  tm2 <- c("L1.n", "L2.n", "w", "k")
  expect_equal(round(slopes(f2, tm2), 4), c(0.8497, -0.1058, -0.4105, 0.2569))
  expect_equal(round(ses(f2, tm2), 4), c(0.1276, 0.1070, 0.1694, 0.0590))
  expect_equal(f2$diagnostics$n_obs, 751L)

  # as in xtdpdbc, a start next to a unit root is abandoned for the
  # admissible solution
  f3 <- bcmm(d, "n", "firm", "year", covariates = c("w", "k"),
             time_effects = FALSE, control = list(start = c(0.99, 0, 0)))
  expect_true(f3$details$valid_root)
  expect_equal(coef(f3), coef(f1), tolerance = 1e-8)
})

# Independent implementation of the moment functions of Breitung, Kripfganz &
# Hayakawa (2022) for a balanced AR(1) panel with one covariate, written
# directly from the closed form b_T(a) = T^{-1} sum_{t=0}^{T-2} sum_{s=0}^{t} a^s.
bkh_moments <- function(theta, df) {
  ids <- unique(df$id)
  tot <- c(0, 0)
  for (i in ids) {
    di <- df[df$id == i, ]
    di <- di[order(di$t), ]
    n <- nrow(di) - 1L
    y <- di$y[-1]; yl <- di$y[-nrow(di)]; x <- di$x[-1]
    e <- y - theta[1] * yl - theta[2] * x
    et <- e - mean(e)
    b <- sum(vapply(0:(n - 2L), function(t) sum(theta[1]^(0:t)), 0)) / n
    tot <- tot + c(sum(yl * et) + b / (n - 1) * sum(et^2), sum(x * et))
  }
  tot
}

test_that("the bcmm solution solves the closed-form moment equations", {
  df <- sim_dpd(N = 60, T = 6, rho = 0.5, beta = 1, sigma_time = 0, seed = 21)
  fit <- bcmm(df, "y", "id", "t", covariates = "x", time_effects = FALSE)
  th <- unname(coef(fit))
  m <- bkh_moments(th, df)
  expect_lt(max(abs(m)) / nrow(df), 1e-8)

  # analytical Jacobian against central differences of the closed form
  h <- 1e-6
  num <- sapply(1:2, function(j) {
    e <- replace(c(0, 0), j, h)
    (bkh_moments(th + e, df) - bkh_moments(th - e, df)) / (2 * h)
  })
  expect_equal(unname(fit$details$jacobian), num, tolerance = 1e-6)
  # second-order condition: negative definite Jacobian
  expect_true(all(Re(eigen(fit$details$jacobian)$values) < 0))
})

test_that("the within estimator is corrected upwards", {
  df <- sim_dpd(N = 200, T = 6, rho = 0.5, beta = 1, seed = 5)
  fit <- bcmm(df, "y", "id", "t", covariates = "x")
  expect_gt(coef(fit)[["L1.y"]], fit$details$fe[["L1.y"]])
  expect_lt(abs(coef(fit)[["L1.y"]] - 0.5), 0.1)
})

test_that("pair counts follow the observation pattern", {
  ok <- rbind(c(TRUE, TRUE, FALSE, TRUE),    # observed at 1, 2, 4
              c(TRUE, TRUE, TRUE, TRUE))
  C <- gmmcompare:::.pair_counts(ok)
  expect_equal(C[1, ], c(1, 1, 1))  # (1,2), (2,4), (1,4)
  expect_equal(C[2, ], c(3, 2, 1))
})

test_that("impulse responses and their derivatives are correct", {
  a <- c(0.5, -0.2)
  ps <- gmmcompare:::.ar_psi(a, 6L)
  ref <- as.numeric(stats::ARMAtoMA(ar = a, lag.max = 6))
  expect_equal(ps$psi, c(1, ref))
  h <- 1e-6
  for (s in 1:2) {
    e <- replace(c(0, 0), s, h)
    num <- (gmmcompare:::.ar_psi(a + e, 6L)$psi -
              gmmcompare:::.ar_psi(a - e, 6L)$psi) / (2 * h)
    expect_equal(ps$dpsi[, s], num, tolerance = 1e-7)
  }
})

test_that("bcmm handles unbalanced panels with gaps", {
  df <- sim_dpd(N = 150, T = 8, rho = 0.5, beta = 1, seed = 8)
  old <- gmmcompare:::.seed_get()
  set.seed(1)
  df <- df[stats::runif(nrow(df)) > 0.12, ]
  gmmcompare:::.seed_restore(old)
  fit <- bcmm(df, "y", "id", "t", covariates = "x")
  expect_true(fit$details$valid_root)
  expect_true(all(is.finite(coef(fit))))
  expect_lt(abs(coef(fit)[["L1.y"]] - 0.5), 0.12)
  expect_lt(fit$diagnostics$n_obs, 150 * 7)
})

test_that("a failed solve is reported as NA with a note", {
  df <- sim_dpd(N = 80, T = 6, seed = 2)
  fit <- bcmm(df, "y", "id", "t", covariates = "x",
              control = list(maxit = 0))
  expect_true(all(is.na(fit$coef_table$estimate)))
  expect_match(fit$diagnostics$note, "did not converge")
  expect_false(fit$details$no_solution)
  expect_error(bcmm(df, "y", "id", "t", control = list(foo = 1)),
               "Unknown `control`")
  expect_error(bcmm(df, "y", "id", "t", control = list(1e-8)), "named")
  expect_error(bcmm(df, "y", "id", "t", control = list(tol = -1)),
               "positive number")
  expect_error(bcmm(df, "y", "id", "t", control = list(maxit = 2.5)),
               "non-negative integer")
  expect_error(bcmm(df, "y", "id", "t", control = list(start = 0.5)),
               "length 5")
  # a user-supplied start leads to the same admissible root
  ref <- bcmm(df, "y", "id", "t", time_effects = FALSE)
  alt <- bcmm(df, "y", "id", "t", time_effects = FALSE,
              control = list(start = 0.1))
  expect_equal(coef(alt), coef(ref), tolerance = 1e-8)
})

# Closed-form moment function of a balanced AR(1) panel without covariates.
ar1_moment <- function(a, df) {
  sum(vapply(split(df, df$id), function(di) {
    di <- di[order(di$t), ]
    n <- nrow(di) - 1L
    e <- di$y[-1] - a * di$y[-nrow(di)]
    et <- e - mean(e)
    b <- sum(vapply(0:(n - 2L), function(t) sum(a^(0:t)), 0)) / n
    sum(di$y[-nrow(di)] * et) + b / (n - 1) * sum(et^2)
  }, 0))
}

test_that("a sample without a solution is reported as such", {
  # In this sample the corrected moment function stays above zero.
  df <- sim_dpd(N = 100, T = 6, beta = NULL, seed = 1)
  expect_true(all(vapply(seq(-0.9, 1.5, by = 0.05), ar1_moment, 0, df = df) > 0))
  fit <- bcmm(df, "y", "id", "t", time_effects = FALSE)
  expect_false(fit$details$valid_root)
  expect_true(fit$details$no_solution)
  expect_true(is.na(coef(fit)[["L1.y"]]))
  expect_match(fit$diagnostics$note, "no solution in this sample")
  expect_output(print(fit), "Note: the moment equations appear to have no")
  # the within estimate is still available
  expect_true(is.finite(fit$details$fe[["L1.y"]]))
})
