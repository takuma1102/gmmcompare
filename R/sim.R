# Synthetic dynamic panel generator for examples, tests and quick experiments.

#' Simulate a linear dynamic panel with unit effects
#'
#' Generates a long panel from
#' \deqn{y_{it} = \sum_{l=1}^{p} \rho_l y_{i,t-l} + \sum_k \beta_k x_{k,it} +
#'   \mu_i + \delta_t + u_{it},}
#' \deqn{x_{k,it} = \phi\, x_{k,i,t-1} + \tau \mu_i + \gamma u_{i,t-1} +
#'   v_{k,it},}
#' so the covariates are correlated with the unit effects (through `x_fe`) and
#' the true coefficients are known. With `feedback = 0` the covariates are
#' strictly exogenous; `feedback != 0` makes them predetermined.
#'
#' @details
#' The process runs for `burn` pre-sample periods before the `T` observed
#' ones. A long burn-in puts every unit close to its stationary distribution,
#' which is what the additional moment conditions of system GMM require.
#' With `burn = 0` every unit starts at zero, away from its own long-run
#' level, so the initial deviations from the long-run level are correlated
#' with the unit effects and system GMM is no longer consistent, while
#' difference GMM and the bias-corrected method of moments are unaffected.
#'
#' @param N Number of units.
#' @param T Number of observed periods per unit.
#' @param rho Autoregressive coefficient(s) of the outcome; a vector gives a
#'   higher-order model.
#' @param beta Coefficient(s) of the covariates; `NULL` or a zero-length
#'   vector gives a pure autoregression. One covariate is named `x`, several
#'   are named `x1`, `x2`, ...
#' @param x_rho Autoregressive coefficient \eqn{\phi} of the covariates.
#' @param x_fe Loading \eqn{\tau} of the unit effect on the covariates.
#' @param feedback Effect \eqn{\gamma} of the lagged outcome error on the
#'   covariates.
#' @param sigma_mu,sigma_u Standard deviations of the unit effects and of the
#'   idiosyncratic errors.
#' @param sigma_time Standard deviation of the common time effects
#'   \eqn{\delta_t}.
#' @param hetero If `TRUE`, the error variance differs across units
#'   (\eqn{\sigma_i^2 = \sigma_u^2 \cdot U(0.5, 1.5)}).
#' @param burn Number of pre-sample periods (see Details).
#' @param unbalanced If `TRUE`, each unit is observed over a random
#'   contiguous window of at least `ceiling(2 * T / 3)` periods.
#' @param seed Optional RNG seed; the global RNG state is restored afterwards.
#' @return A long `data.frame` with columns `id`, `t`, `y` and the
#'   covariate(s). The true coefficients are stored in `attr(., "truth")`, a
#'   named vector using the term names of [gmm_compare()] (`L1.y`, ..., `x`),
#'   which can be passed to the `truth` argument of
#'   [autoplot.gmm_comparison()].
#' @examples
#' df <- sim_dpd(N = 100, T = 6, rho = 0.6, beta = 1, seed = 42)
#' head(df)
#' attr(df, "truth")
#' @export
sim_dpd <- function(N = 200, T = 8, rho = 0.5, beta = 1, x_rho = 0.5,
                    x_fe = 0.5, feedback = 0, sigma_mu = 1, sigma_u = 1,
                    sigma_time = 0.3, hetero = FALSE, burn = 50L,
                    unbalanced = FALSE, seed = NULL) {
  if (!is.null(seed)) {
    old <- .seed_get(); on.exit(.seed_restore(old), add = TRUE)
    set.seed(seed)
  }
  stopifnot(N >= 2, T >= 3, burn >= 0, length(rho) >= 1L)
  rho <- as.numeric(rho); p <- length(rho)
  beta <- as.numeric(beta); k <- length(beta)
  n_all <- as.integer(burn) + as.integer(T)

  mu <- stats::rnorm(N, sd = sigma_mu)
  s_i <- if (hetero) sigma_u * sqrt(stats::runif(N, 0.5, 1.5)) else rep(sigma_u, N)
  delta <- c(rep(0, burn), stats::rnorm(T, sd = sigma_time))

  Y <- matrix(0, N, n_all)
  X <- array(0, c(N, n_all, k))
  u_prev <- numeric(N)
  x_prev <- matrix(0, N, k)
  for (t in seq_len(n_all)) {
    u <- stats::rnorm(N, sd = s_i)
    x_now <- x_rho * x_prev + x_fe * mu + feedback * u_prev +
      matrix(stats::rnorm(N * k), N, k)
    ar <- numeric(N)
    for (l in seq_len(p)) if (t - l >= 1L) ar <- ar + rho[l] * Y[, t - l]
    Y[, t] <- ar + drop(x_now %*% beta) + mu + delta[t] + u
    X[, t, ] <- x_now
    u_prev <- u; x_prev <- x_now
  }

  keep <- (burn + 1L):n_all
  out <- data.frame(id = rep(seq_len(N), each = T), t = rep(seq_len(T), times = N),
                    y = as.vector(t(Y[, keep, drop = FALSE])))
  x_names <- if (k == 1L) "x" else if (k > 1L) paste0("x", seq_len(k)) else character(0)
  for (j in seq_len(k)) {
    out[[x_names[j]]] <- as.vector(t(matrix(X[, keep, j], N, T)))
  }
  if (isTRUE(unbalanced)) {
    min_len <- ceiling(2 * T / 3)
    len <- sample(min_len:T, N, replace = TRUE)
    first <- vapply(len, function(l) sample.int(T - l + 1L, 1L), integer(1))
    obs <- out$t >= first[out$id] & out$t < (first + len)[out$id]
    out <- out[obs, , drop = FALSE]
    rownames(out) <- NULL
  }
  attr(out, "truth") <- stats::setNames(c(rho, beta),
                                        c(paste0("L", seq_len(p), ".y"), x_names))
  out
}
