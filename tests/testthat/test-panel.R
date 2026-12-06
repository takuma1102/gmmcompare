test_that("panel_lags lags within unit and respects gaps", {
  d <- data.frame(id = c(1, 1, 1, 2, 2, 2), t = c(1, 2, 4, 1, 2, 3),
                  v = c(10, 11, 13, 20, 21, 22))
  out <- panel_lags(d, "v", "id", "t", k = 1:2)
  expect_named(out, c("id", "t", "v", "L1.v", "L2.v"))
  expect_equal(out$L1.v, c(NA, 10, NA, NA, 20, 21))   # t = 4 has no t = 3
  expect_equal(out$L2.v, c(NA, NA, 11, NA, NA, 20))
  # row order is preserved even when the input is unsorted
  sh <- d[c(6, 1, 4, 3, 2, 5), ]
  expect_equal(panel_lags(sh, "v", "id", "t")$L1.v, c(21, NA, NA, NA, 10, 20))
  expect_error(panel_lags(d, "v", "id", "t", k = 0), "positive integers")
  expect_error(panel_lags(d, "nope", "id", "t"), "not found")
})

test_that("results do not depend on row order or on the time unit", {
  df <- sim_dpd(N = 60, T = 6, seed = 3)
  a <- bcmm(df, "y", "id", "t", covariates = "x")
  old <- gmmcompare:::.seed_get()
  set.seed(4)
  sh <- df[sample(nrow(df)), ]
  gmmcompare:::.seed_restore(old)
  sh$id <- paste0("unit", sh$id)
  sh$t <- 1990 + 5 * sh$t          # five-year periods
  b <- bcmm(sh, "y", "id", "t", covariates = "x")
  expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-10)
  g1 <- dpd_gmm(df, "y", "id", "t", covariates = "x", collapse = TRUE)
  g2 <- dpd_gmm(sh, "y", "id", "t", covariates = "x", collapse = TRUE)
  expect_equal(unname(coef(g1)), unname(coef(g2)), tolerance = 1e-10)
})

test_that("a period missing for every unit counts as a gap", {
  ti <- gmmcompare:::.time_index(c(2001, 2002, 2004, 2001, 2002, 2004))
  expect_equal(ti$index, c(1L, 2L, 4L, 1L, 2L, 4L))
  expect_equal(ti$times, 2001:2004)
  # 1, 2, 2.5 sits on a regular half-period grid; 1, 2, 2.7 sits on none
  expect_equal(gmmcompare:::.time_index(c(1, 2, 2.5))$index, c(1L, 3L, 4L))
  expect_error(gmmcompare:::.time_index(c(1, 2, 2.7)), "regularly spaced")
  expect_error(gmmcompare:::.time_index(as.Date("2020-01-01") + 0:2),
               "numeric period index")
  expect_equal(gmmcompare:::.time_index(c("b", "a", "c"))$index, c(2L, 1L, 3L))
})

test_that("invalid inputs give informative errors", {
  df <- sim_dpd(N = 30, T = 5, seed = 1)
  expect_error(gmm_compare(as.list(df), "y", "id", "t"), "data frame")
  expect_error(gmm_compare(df, "nope", "id", "t"), "not found")
  expect_error(gmm_compare(df, "y", "id", "t", covariates = "y"), "distinct")
  df$chr <- "a"
  expect_error(gmm_compare(df, "y", "id", "t", covariates = "chr"), "numeric")
  expect_error(gmm_compare(rbind(df, df[1, ]), "y", "id", "t"), "duplicated")
  expect_error(gmm_compare(df, "y", "id", "t", lags = 0), "positive integer")
  expect_error(gmm_compare(df, "y", "id", "t", lags = 4), "time periods")
  # a covariate named like an automatically added lag of the outcome
  d1 <- panel_lags(df, "y", "id", "t")
  expect_error(gmm_compare(d1, "y", "id", "t", covariates = "L1.y"),
               "clash with the lags of the outcome")
  expect_no_error(bcmm(d1, "x", "id", "t", covariates = "L1.y"))
  d2 <- df; d2$id[1] <- NA
  expect_warning(gmm_compare(d2, "y", "id", "t", methods = "BCMM"),
                 "missing unit or time")
})
