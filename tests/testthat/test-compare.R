coef_cols <- c("method", "term", "estimate", "std.error", "statistic",
               "p.value", "conf.low", "conf.high", "engine", "note")
diag_cols <- c("method", "estimator", "n_obs", "n_units", "n_instruments",
               "hansen", "hansen_df", "hansen_p", "sargan", "sargan_p",
               "ar1", "ar1_p", "ar2", "ar2_p", "note")

test_that("gmm_compare returns the shared tidy schema", {
  df <- sim_dpd(N = 120, T = 6, rho = 0.5, beta = 1, seed = 4)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
  expect_s3_class(cmp, "gmm_comparison")
  expect_s3_class(cmp$coef, "gmm_coef_tbl")
  expect_s3_class(cmp$diagnostics, "gmm_diag_tbl")
  expect_identical(names(cmp$coef), coef_cols)
  expect_identical(names(cmp$diagnostics), diag_cols)
  meths <- c("OLS", "FE", "DGMM", "DGMM-c", "SGMM", "SGMM-c", "BCMM")
  expect_identical(unique(cmp$coef$method), meths)
  expect_identical(cmp$diagnostics$method, meths)
  expect_setequal(cmp$coef$term, c("L1.y", "x"))
  expect_true(all(is.finite(cmp$coef$estimate)))
  expect_true(all(cmp$coef$std.error > 0))
  expect_named(cmp$fits, meths)
  expect_true(cmp$panel$balanced)
})

test_that("OLS and the within estimator bracket the consistent estimators", {
  df <- sim_dpd(N = 400, T = 7, rho = 0.5, beta = 1, seed = 10)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
  ar <- cmp$coef[cmp$coef$term == "L1.y", ]
  est <- stats::setNames(ar$estimate, ar$method)
  expect_gt(est[["OLS"]], est[["BCMM"]])
  expect_lt(est[["FE"]], est[["BCMM"]])
  for (m in c("DGMM", "DGMM-c", "SGMM", "SGMM-c", "BCMM"))
    expect_lt(abs(est[[m]] - 0.5), 0.15)
})

test_that("collapsing reduces the instrument count", {
  df <- sim_dpd(N = 120, T = 7, seed = 3)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
  d <- cmp$diagnostics
  ni <- stats::setNames(d$n_instruments, d$method)
  expect_lt(ni[["DGMM-c"]], ni[["DGMM"]])
  expect_lt(ni[["SGMM-c"]], ni[["SGMM"]])
  expect_gt(ni[["SGMM"]], ni[["DGMM"]])
  expect_true(all(is.na(ni[c("OLS", "FE", "BCMM")])))
  # T = 7, one lag: 5 differenced periods, lags 2..t-1 of y -> 15 columns,
  # plus one covariate and five time dummies
  expect_equal(ni[["DGMM"]], 15L + 1L + 5L)
  expect_equal(ni[["DGMM-c"]], 5L + 1L + 5L)
})

test_that("method selection, exclusion and reference rows work", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x",
                     methods = c("BCMM", "DGMM-c"), reference = FALSE)
  expect_identical(unique(cmp$coef$method), c("BCMM", "DGMM-c"))
  cmp2 <- gmm_compare(df, "y", "id", "t", covariates = "x", exclude = "SGMM")
  expect_false("SGMM" %in% cmp2$coef$method)
  expect_true(all(c("OLS", "FE") %in% cmp2$coef$method))
  expect_error(gmm_compare(df, "y", "id", "t", methods = "FOO"),
               "Unknown method")
  expect_warning(gmm_compare(df, "y", "id", "t", methods = "BCMM",
                             exclude = "BAR"), "unknown method")
  expect_error(gmm_compare(df, "y", "id", "t", methods = "BCMM",
                           exclude = "BCMM", reference = FALSE),
               "No methods left")
})

test_that("a failing method is reported and the others still run", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  df$z <- df$t^2          # only varies over time: collinear with time dummies
  msgs <- capture_messages(
    cmp <- gmm_compare(df, "y", "id", "t", covariates = c("x", "z"),
                       methods = c("DGMM-c", "BCMM"), reference = FALSE))
  expect_length(msgs, 2L)
  expect_match(msgs, "failed")
  expect_true(all(is.na(cmp$coef$estimate)))
  expect_true(all(nzchar(cmp$diagnostics$note)))
  expect_output(print(cmp), "Notes:")
})

test_that("higher-order models, one-step GMM and no time effects run", {
  df <- sim_dpd(N = 150, T = 8, rho = c(0.5, -0.2), beta = c(1, -0.5), seed = 5)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = c("x1", "x2"), lags = 2,
                     step = "one", time_effects = FALSE)
  expect_setequal(cmp$coef$term, c("L1.y", "L2.y", "x1", "x2"))
  expect_true(all(is.finite(cmp$coef$estimate)))
  expect_match(cmp$fits$DGMM$estimator, "one-step")
})

test_that("predetermined and endogenous covariates add GMM-type instruments", {
  df <- sim_dpd(N = 150, T = 7, feedback = 0.5, seed = 6)
  ex <- dpd_gmm(df, "y", "id", "t", covariates = "x", collapse = TRUE)
  pre <- dpd_gmm(df, "y", "id", "t", covariates = "x", predetermined = "x",
                 collapse = TRUE)
  en <- dpd_gmm(df, "y", "id", "t", covariates = "x", endogenous = "x",
                collapse = TRUE)
  ni <- c(ex$diagnostics$n_instruments, pre$diagnostics$n_instruments,
          en$diagnostics$n_instruments)
  expect_gt(ni[2], ni[1])
  expect_equal(ni[2], ni[3] + 1L)     # lags 1..T-1 versus 2..T-1
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x",
                     predetermined = "x", methods = c("DGMM-c", "BCMM"))
  expect_match(cmp$diagnostics$note[cmp$diagnostics$method == "BCMM"],
               "strictly exogenous")
  expect_error(dpd_gmm(df, "y", "id", "t", covariates = "x",
                       predetermined = "x", endogenous = "x"),
               "both predetermined and endogenous")
  expect_error(dpd_gmm(df, "y", "id", "t", predetermined = "x"),
               "subset of `covariates`")
})

test_that("maxlag restricts the instrument set", {
  df <- sim_dpd(N = 120, T = 8, seed = 2)
  full <- dpd_gmm(df, "y", "id", "t")
  cut <- dpd_gmm(df, "y", "id", "t", maxlag = 3)
  expect_lt(cut$diagnostics$n_instruments, full$diagnostics$n_instruments)
  # periods 3..8: lag 2 only at t = 3, lags 2..3 afterwards -> 1 + 2 * 5
  expect_equal(unname(cut$details$instrument_blocks[1]), 11L)
  expect_error(dpd_gmm(df, "y", "id", "t", maxlag = 1), "maxlag")
})

test_that("gmm_table and print methods produce a side-by-side table", {
  df <- sim_dpd(N = 100, T = 6, seed = 9)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
  tab <- gmm_table(cmp, stars = TRUE)
  expect_s3_class(tab, "gmm_table")
  expect_identical(names(tab), c("term", unique(cmp$coef$method)))
  expect_equal(nrow(tab), 2 * 2 + 6)
  expect_true(any(grepl("\\*", tab$BCMM)))
  expect_match(tab$BCMM[2], "^\\(.*\\)$")
  expect_identical(nrow(gmm_table(cmp, diagnostics = FALSE)), 4L)
  expect_output(print(cmp), "Hansen J")
  expect_output(print(cmp$fits$SGMM), "Instrument columns")
  expect_output(print(cmp$fits$BCMM), "Bias-corrected")
  expect_output(print(cmp$coef), "conf.low")
  expect_output(print(cmp$diagnostics), "n_instruments")
  expect_error(gmm_table(df), "gmm_comparison")
})

test_that("long-run effects use the delta method", {
  df <- sim_dpd(N = 200, T = 7, rho = 0.5, beta = 1, seed = 12)
  cmp <- gmm_compare(df, "y", "id", "t", covariates = "x",
                     methods = "BCMM", reference = FALSE)
  lr <- long_run(cmp)
  f <- cmp$fits$BCMM
  b <- coef(f); V <- vcov(f)
  a <- b[["L1.y"]]; bx <- b[["x"]]
  expect_equal(lr$estimate[lr$term == "persistence"], a)
  expect_equal(lr$estimate[lr$term == "x (long-run)"], bx / (1 - a))
  g <- c(bx / (1 - a)^2, 1 / (1 - a))
  se <- sqrt(drop(t(g) %*% V[c("L1.y", "x"), c("L1.y", "x")] %*% g))
  expect_equal(lr$std.error[lr$term == "x (long-run)"], se)
  expect_identical(long_run(f)$estimate, lr$estimate)
  expect_error(long_run(1), "gmm_comparison")
})

test_that("standard S3 accessors work on fits", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  fit <- dpd_gmm(df, "y", "id", "t", covariates = "x")
  expect_named(coef(fit))
  expect_true("L1.y" %in% names(coef(fit)))
  expect_equal(dim(vcov(fit)), rep(length(coef(fit)), 2))
  expect_equal(stats::nobs(fit), 80L * 4L)
  expect_error(dpd_gmm(df, "y", "id", "t", conf_level = 1.2), "conf_level")
  # normal-theory intervals from coef() and vcov() match the tidy table
  ci <- stats::confint(fit)[c("L1.y", "x"), ]
  expect_equal(unname(ci[, 1]), fit$coef_table$conf.low)
  expect_equal(unname(ci[, 2]), fit$coef_table$conf.high)
})

test_that("summary() shows every parameter, print() the slopes only", {
  df <- sim_dpd(N = 80, T = 6, seed = 1)
  sys <- dpd_gmm(df, "y", "id", "t", covariates = "x",
                 transformation = "system", collapse = TRUE)
  out <- capture.output(print(sys))
  expect_false(any(grepl("time\\.|Intercept", out)))
  sm <- summary(sys)
  expect_s3_class(sm, c("summary.dpd_fit", "dpd_fit"))
  out <- capture.output(print(sm))
  expect_true(any(grepl("\\(Intercept\\)", out)))
  expect_equal(sum(grepl("^ *time\\.", out)), sum(grepl("^time\\.", names(coef(sys)))))
  expect_true(any(grepl("Hansen J", out)))
  expect_output(print(summary(bcmm(df, "y", "id", "t", covariates = "x"))),
                "time\\.")
})
