test_that("sim_dpd returns a balanced long panel with the truth attached", {
  df <- sim_dpd(N = 20, T = 5, rho = 0.4, beta = c(1, 2), seed = 1)
  expect_equal(nrow(df), 100L)
  expect_named(df, c("id", "t", "y", "x1", "x2"))
  expect_equal(attr(df, "truth"), c(L1.y = 0.4, x1 = 1, x2 = 2))
  one <- sim_dpd(N = 10, T = 4, beta = 0.5, seed = 1)
  expect_named(one, c("id", "t", "y", "x"))
  ar <- sim_dpd(N = 10, T = 4, rho = c(0.3, 0.1), beta = NULL, seed = 1)
  expect_named(ar, c("id", "t", "y"))
  expect_equal(attr(ar, "truth"), c(L1.y = 0.3, L2.y = 0.1))
})

test_that("sim_dpd is reproducible and leaves the RNG state untouched", {
  set.seed(99)
  before <- .Random.seed
  a <- sim_dpd(N = 15, T = 4, seed = 7)
  expect_identical(.Random.seed, before)
  b <- sim_dpd(N = 15, T = 4, seed = 7)
  expect_identical(a, b)
  expect_false(identical(a$y, sim_dpd(N = 15, T = 4, seed = 8)$y))
})

test_that("unbalanced panels keep contiguous windows", {
  df <- sim_dpd(N = 50, T = 9, unbalanced = TRUE, seed = 2)
  len <- tapply(df$t, df$id, length)
  span <- tapply(df$t, df$id, function(v) diff(range(v)) + 1)
  expect_true(all(len == span))
  expect_true(all(len >= 6) && any(len < 9))
})
