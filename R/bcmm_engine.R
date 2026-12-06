# Level-equation estimators: pooled OLS, the within (fixed-effects) estimator,
# and the bias-corrected method-of-moments estimator of Breitung, Kripfganz &
# Hayakawa (2022).

# Long (row-per-observation) level data, ordered by unit then period.
#' @keywords internal
#' @noRd
.level_data <- function(des, min_obs = 1L) {
  ok <- des$okL
  n_i <- rowSums(ok)
  ok[n_i < min_obs, ] <- FALSE
  if (!any(ok))
    stop("No usable observations after removing missing values and lags.",
         call. = FALSE)
  ui <- row(ok)[ok]; ti <- col(ok)[ok]
  o <- order(ui, ti)
  ui <- ui[o]; ti <- ti[o]
  y <- des$panel$Y[ok][o]
  k_s <- length(des$slopes)
  R <- matrix(0, length(y), k_s, dimnames = list(NULL, des$slopes))
  for (j in seq_len(k_s)) R[, j] <- des$RL[, , j][ok][o]

  act <- sort(unique(ti))
  td_s <- if (des$time_effects) act[-1L] else integer(0)
  TD <- matrix(0, length(y), length(td_s))
  for (j in seq_along(td_s)) TD[, j] <- as.numeric(ti == td_s[j])
  colnames(TD) <- if (length(td_s)) paste0("time.", des$panel$times[td_s]) else NULL

  g <- as.integer(factor(ui))
  list(y = y, R = R, TD = TD, unit = ui, period = ti, g = g,
       n_units = max(g), ok = ok, td_s = td_s)
}

# Within transformation by group.
#' @keywords internal
#' @noRd
.within <- function(M, g, n_i) {
  M <- as.matrix(M)
  M - rowsum(M, g, reorder = FALSE)[g, , drop = FALSE] / n_i[g]
}

# Cluster-robust sandwich for a linear estimator with bread `A` (the inverse
# cross-product) and per-observation scores `W * e`, clustered by unit.
#' @keywords internal
#' @noRd
.cluster_vcov <- function(A, W, e, g) {
  S <- crossprod(rowsum(W * e, g, reorder = FALSE))
  A %*% S %*% A
}

# Pooled OLS in levels (with a constant and, optionally, time dummies).
#' @keywords internal
#' @noRd
.ols_engine <- function(des) {
  ld <- .level_data(des)
  W <- cbind(ld$R, ld$TD, "(Intercept)" = 1)
  A <- .solve_reg(crossprod(W))
  b <- drop(A %*% crossprod(W, ld$y))
  e <- ld$y - drop(W %*% b)
  V <- .cluster_vcov(A, W, e, ld$g)
  names(b) <- colnames(W); dimnames(V) <- list(colnames(W), colnames(W))
  list(coef = b, vcov = V, slopes = des$slopes, n_obs = length(ld$y),
       n_units = ld$n_units, n_params = length(b))
}

# Within (fixed-effects) estimator.
#' @keywords internal
#' @noRd
.fe_engine <- function(des) {
  ld <- .level_data(des, min_obs = 2L)
  n_i <- tabulate(ld$g, ld$n_units)
  W <- .within(cbind(ld$R, ld$TD), ld$g, n_i)
  y <- drop(.within(ld$y, ld$g, n_i))
  A <- .solve_reg(crossprod(W))
  b <- drop(A %*% crossprod(W, y))
  e <- y - drop(W %*% b)
  V <- .cluster_vcov(A, W, e, ld$g)
  names(b) <- colnames(W); dimnames(V) <- list(colnames(W), colnames(W))
  list(coef = b, vcov = V, slopes = des$slopes, n_obs = length(y),
       n_units = ld$n_units, n_params = length(b))
}

# Impulse responses psi_0..psi_J of the AR polynomial with coefficients `a`,
# and their derivatives with respect to each coefficient.
#   psi_0 = 1, psi_j = sum_l a_l psi_{j-l};  d psi_j / d a_s = (psi * psi)_{j-s}
#' @keywords internal
#' @noRd
.ar_psi <- function(a, J) {
  p <- length(a)
  psi <- numeric(J + 1L)
  psi[1L] <- 1
  for (j in seq_len(J)) {
    l <- seq_len(min(j, p))
    psi[j + 1L] <- sum(a[l] * psi[j + 1L - l])
  }
  conv <- numeric(J + 1L)
  for (j in 0:J) conv[j + 1L] <- sum(psi[1L:(j + 1L)] * psi[(j + 1L):1L])
  dpsi <- matrix(0, J + 1L, p)
  for (s in seq_len(p)) {
    if (s <= J) dpsi[(s + 1L):(J + 1L), s] <- conv[1L:(J + 1L - s)]
  }
  list(psi = psi, dpsi = dpsi)
}

# C[i, d] = number of pairs of observed periods of unit i that are d periods
# apart (d = 1, ..., T - 1), for a logical N x T availability matrix.
#' @keywords internal
#' @noRd
.pair_counts <- function(ok) {
  n_t <- ncol(ok)
  C <- matrix(0, nrow(ok), n_t - 1L)
  for (d in seq_len(n_t - 1L)) {
    C[, d] <- rowSums(ok[, seq_len(n_t - d), drop = FALSE] &
                        ok[, (d + 1L):n_t, drop = FALSE])
  }
  C
}

# Bias-corrected method of moments (Breitung, Kripfganz & Hayakawa 2022),
# fixed-effects version.
#
# For unit i with observed periods S_i (T_i of them), residuals
# e_it = y_it - sum_l a_l y_{i,t-l} - x_it'b and within-demeaned residuals
# e~_it, the moment functions are
#
#   m_{a_l,i} = sum_t y_{i,t-l} e~_it + b_{i,l}(a) / (T_i - 1) * sum_t e~_it^2
#   m_{b,i}   = sum_t x_it e~_it
#
# with b_{i,l}(a) = (1/T_i) sum_{s,t in S_i, s-t >= l} psi_{s-t-l}(a). The
# second term in m_a offsets the expectation of the first (the Nickell bias of
# the within-estimator's first-order condition), so E[m_i] = 0 at the truth
# for every fixed T_i. For a balanced panel and one lag b_{i,1} reduces to
# b_T(a) = T^{-1} sum_{t=0}^{T-2} sum_{s=0}^{t} a^s of the paper. Writing the
# correction in terms of the observation pattern S_i extends it to unbalanced
# panels, including panels with gaps.
#' @keywords internal
#' @noRd
.bcmm_engine <- function(des, tol = 1e-10, maxit = 100L, start = NULL) {
  ld <- .level_data(des, min_obs = 2L)
  p <- des$p; n_t <- des$T
  g <- ld$g; n_u <- ld$n_units
  n_i <- tabulate(g, n_u)
  Wraw <- cbind(ld$R, ld$TD)
  k <- ncol(Wraw)
  W <- .within(Wraw, g, n_i)
  y <- drop(.within(ld$y, g, n_i))
  WtW <- crossprod(W)
  A_fe <- .solve_reg(WtW)
  th_fe <- drop(A_fe %*% crossprod(W, y))

  used <- which(rowSums(ld$ok) > 0)
  C <- .pair_counts(ld$ok[used, , drop = FALSE])

  state <- function(th) {
    e <- y - drop(W %*% th)
    ps <- .ar_psi(th[seq_len(p)], n_t - 2L)
    s_i <- drop(rowsum(e^2, g, reorder = FALSE))
    kap <- matrix(0, n_u, p)
    for (l in seq_len(p)) {
      if (l <= n_t - 1L) {
        idx <- l:(n_t - 1L)
        kap[, l] <- drop(C[, idx, drop = FALSE] %*% ps$psi[seq_along(idx)]) /
          (n_i * (n_i - 1))
      }
    }
    WE <- rowsum(W * e, g, reorder = FALSE)
    Mi <- WE
    Mi[, seq_len(p)] <- Mi[, seq_len(p), drop = FALSE] + kap * s_i
    list(e = e, ps = ps, s_i = s_i, kap = kap, WE = WE, Mi = Mi,
         G = colSums(Mi))
  }
  jacobian <- function(st) {
    J <- -WtW
    for (l in seq_len(p)) {
      if (l > n_t - 1L) next
      idx <- l:(n_t - 1L)
      for (s in seq_len(p)) {
        dk <- drop(C[, idx, drop = FALSE] %*% st$ps$dpsi[seq_along(idx), s]) /
          (n_i * (n_i - 1))
        J[l, s] <- J[l, s] + sum(dk * st$s_i)
      }
      J[l, ] <- J[l, ] - 2 * colSums(st$kap[, l] * st$WE)
    }
    J
  }
  scl <- sqrt(diag(WtW) * sum(y^2))
  crit <- function(st) sqrt(sum((st$G / scl)^2))

  # `stalled` marks a run that stopped before `maxit` because no step reduced
  # the criterion any further, i.e. at a point where the moment functions are
  # not zero and cannot be brought closer to zero locally.
  newton <- function(th) {
    st <- state(th)
    f <- crit(st)
    conv <- FALSE
    stalled <- FALSE
    it <- 0L
    while (it < maxit) {
      it <- it + 1L
      J <- jacobian(st)
      step <- tryCatch(solve(J, st$G), error = function(e) NULL)
      if (is.null(step) || any(!is.finite(step))) { stalled <- TRUE; break }
      lam <- 1
      repeat {
        th_new <- th - lam * step
        st_new <- tryCatch(state(th_new), error = function(e) NULL)
        f_new <- if (is.null(st_new)) Inf else crit(st_new)
        if (is.finite(f_new) && f_new < f) break
        lam <- lam / 2
        if (lam < 1e-8) break
      }
      if (lam < 1e-8) { stalled <- TRUE; break }
      delta <- max(abs(th_new - th))
      th <- th_new; st <- st_new; f <- f_new
      if (delta < tol || f < tol) { conv <- TRUE; break }
    }
    J <- jacobian(st)
    ev <- tryCatch(eigen(J, only.values = TRUE)$values,
                   error = function(e) NA_complex_)
    valid <- conv && all(is.finite(Re(ev))) && all(Re(ev) < 0)
    list(theta = th, st = st, J = J, converged = conv, valid = valid,
         stalled = stalled, iterations = it, criterion = f)
  }

  # Starting values: the within estimator first (as it is the solution of the
  # uncorrected moments), then a grid over the first autoregressive
  # coefficient with the remaining parameters set by least squares. A root is
  # accepted only if the Jacobian of the moments is negative definite, the
  # second-order condition that singles out the correct solution.
  starts <- list(th_fe)
  if (!is.null(start)) {
    if (!is.numeric(start) || length(start) != k || anyNA(start))
      stop("`control$start` must be a numeric vector of length ", k,
           " (", paste(colnames(Wraw), collapse = ", "), ").", call. = FALSE)
    starts <- c(list(as.numeric(start)), starts)
  }
  if (k > p) {
    Wx <- W[, -seq_len(p), drop = FALSE]
    Ax <- .solve_reg(crossprod(Wx))
  }
  for (a1 in c(0.5, 0, 0.9, 0.25, 0.75, -0.5, 0.99)) {
    th0 <- numeric(k)
    th0[1L] <- a1
    if (k > p)
      th0[-seq_len(p)] <- drop(Ax %*% crossprod(Wx, y - a1 * W[, 1L]))
    starts <- c(starts, list(th0))
  }
  fit <- NULL
  n_try <- 0L
  all_stalled <- TRUE
  for (th0 in starts) {
    n_try <- n_try + 1L
    cand <- newton(th0)
    if (cand$valid) { fit <- cand; break }
    all_stalled <- all_stalled && cand$stalled
    if (is.null(fit) || (cand$converged && !fit$converged)) fit <- cand
  }

  # `no_solution`: every start ended at a point where the moment functions
  # are not zero and no step brings them closer to zero. The corrected moment
  # functions need not cross zero in a given sample.
  cn <- colnames(Wraw)
  out <- list(slopes = des$slopes, n_obs = length(y), n_units = n_u,
              n_params = k, converged = fit$converged, valid_root = fit$valid,
              no_solution = !fit$valid && !fit$converged && all_stalled,
              n_starts = n_try, iterations = fit$iterations,
              criterion = fit$criterion,
              fe = stats::setNames(th_fe, cn))
  if (!fit$valid) {
    out$coef <- stats::setNames(rep(NA_real_, k), cn)
    out$vcov <- matrix(NA_real_, k, k, dimnames = list(cn, cn))
    out$ar1 <- out$ar2 <- c(statistic = NA_real_, p.value = NA_real_)
    return(out)
  }
  th <- fit$theta
  Jinv <- solve(fit$J)
  V <- Jinv %*% crossprod(fit$st$Mi) %*% t(Jinv)
  names(th) <- cn; dimnames(V) <- list(cn, cn)
  out$coef <- th
  out$vcov <- V
  out$jacobian <- structure(fit$J, dimnames = list(cn, cn))

  # Arellano-Bond-type serial-correlation test on first-differenced residuals,
  # with the sampling error of the coefficients accounted for through the
  # influence function of the moment estimator: theta_hat - theta ~ -J^{-1}
  # sum_i m_i.
  U <- matrix(NA_real_, des$N, n_t)
  U[cbind(ld$unit, ld$period)] <- ld$y - drop(Wraw %*% th)
  dU <- .diffmat(U)
  dW <- lapply(seq_len(k), function(j) {
    M <- matrix(NA_real_, des$N, n_t)
    M[cbind(ld$unit, ld$period)] <- Wraw[, j]
    .diffmat(M)
  })
  JtinvM <- function(EX) drop(fit$st$Mi %*% solve(t(fit$J), EX))
  ar <- function(order) {
    if (n_t - order < 2L) return(c(statistic = NA_real_, p.value = NA_real_))
    w <- .lagmat(dU, order)
    pr <- w * dU
    live <- !is.na(pr)
    if (!any(live)) return(c(statistic = NA_real_, p.value = NA_real_))
    w[!live] <- 0
    num_all <- rowSums(w * replace(dU, !live, 0))
    EX <- vapply(dW, function(M) sum(w * replace(M, !live, 0)), numeric(1))
    infl <- num_all[used] + JtinvM(EX)
    den <- sum(infl^2)
    if (!is.finite(den) || den <= 0)
      return(c(statistic = NA_real_, p.value = NA_real_))
    z <- sum(num_all) / sqrt(den)
    c(statistic = z, p.value = .pnorm2(z))
  }
  out$ar1 <- ar(1L)
  out$ar2 <- ar(2L)
  out
}
