# Native difference / system GMM engine (Arellano & Bond 1991; Arellano &
# Bover 1995; Blundell & Bond 1998), with collapsed instruments (Roodman 2009)
# and the Windmeijer (2005) finite-sample correction.
#
# Layout. Every unit contributes the same `m` rows: the first-differenced
# equation for periods p+2..T and -- for system GMM -- the level equation for
# periods p+1..T. Rows that are not observed are filled with zeros in y, X and
# Z, which removes them from every cross-product (the convention of xtabond2
# and plm::pgmm). All big matrices are stored unit-major, i.e. the rows of
# unit i are contiguous.

#' @keywords internal
#' @noRd
.gmm_engine <- function(des, transformation = c("d", "ld"), collapse = FALSE,
                        maxlag = Inf, iv_level = c("diff", "level", "none")) {
  transformation <- match.arg(transformation)
  iv_level <- match.arg(iv_level)
  if (length(maxlag) != 1L || is.na(maxlag) || maxlag < 2 ||
      (is.finite(maxlag) && maxlag != round(maxlag)))
    stop("`maxlag` must be a single integer >= 2 (or Inf for all lags).",
         call. = FALSE)
  sys <- transformation == "ld"
  n <- des$N; n_t <- des$T; p <- des$p
  Y <- des$panel$Y
  RL <- des$RL
  k_s <- length(des$slopes)

  tD <- (p + 2L):n_t; mD <- length(tD)
  tL <- if (sys) (p + 1L):n_t else integer(0); mL <- length(tL)
  m <- mD + mL
  rD <- function(t) t - (p + 1L)
  rL <- function(t) mD + t - p
  rows <- function(r) (seq_len(n) - 1L) * m + r

  okL <- des$okL
  okD <- okL & cbind(FALSE, okL[, -n_t, drop = FALSE])
  actD <- tD[colSums(okD[, tD, drop = FALSE]) > 0]
  actL <- if (sys) tL[colSums(okL[, tL, drop = FALSE]) > 0] else integer(0)
  if (!length(actD))
    stop("No usable first-differenced observations: each unit needs at least ",
         p + 2L, " consecutive periods.", call. = FALSE)

  # ---- parameters ---------------------------------------------------------
  td_s <- integer(0)
  if (des$time_effects) td_s <- if (sys) actL[-1L] else actD
  k_td <- length(td_s)
  has_const <- sys
  k <- k_s + k_td + has_const
  td_names <- if (k_td) paste0("time.", des$panel$times[td_s]) else character(0)
  coef_names <- c(des$slopes, td_names, if (has_const) "(Intercept)")

  # ---- y and X ------------------------------------------------------------
  Xb <- matrix(0, n * m, k)
  yb <- numeric(n * m)
  okb <- logical(n * m)
  for (t in tD) {
    r <- rows(rD(t))
    okb[r] <- okD[, t]
    yb[r] <- Y[, t] - Y[, t - 1L]
    Xb[r, seq_len(k_s)] <- matrix(RL[, t, ] - RL[, t - 1L, ], n, k_s)
  }
  for (t in tL) {
    r <- rows(rL(t))
    okb[r] <- okL[, t]
    yb[r] <- Y[, t]
    Xb[r, seq_len(k_s)] <- matrix(RL[, t, ], n, k_s)
    Xb[r, k] <- 1
  }
  for (j in seq_len(k_td)) {
    s <- td_s[j]
    if (s %in% tD) Xb[rows(rD(s)), k_s + j] <- 1
    if ((s + 1L) %in% tD) Xb[rows(rD(s + 1L)), k_s + j] <- -1
    if (sys) Xb[rows(rL(s)), k_s + j] <- 1
  }
  Xb[!okb, ] <- 0
  yb[!okb] <- 0

  # ---- instruments --------------------------------------------------------
  specs <- list()
  add <- function(r, v, block) {
    specs[[length(specs) + 1L]] <<- list(r = r, v = v, block = block) # nolint: assignment_linter.
  }
  gmm_diff <- function(V, a, label) {
    if (collapse) {
      hi <- min(maxlag, n_t - 1L)
      if (hi < a) return(invisible())
      for (l in a:hi) {
        ts <- tD[tD - l >= 1L]
        if (length(ts)) add(rD(ts), V[, ts - l, drop = FALSE], label)
      }
    } else {
      for (t in tD) {
        hi <- min(maxlag, t - 1L)
        if (hi < a) next
        for (l in a:hi) add(rD(t), V[, t - l, drop = FALSE], label)
      }
    }
    invisible()
  }
  gmm_level <- function(V, a, label) {
    dV <- .diffmat(V)
    ts <- tL[tL - a >= 1L]
    if (!length(ts)) return(invisible())
    if (collapse) {
      add(rL(ts), dV[, ts - (a - 1L), drop = FALSE], label)
    } else {
      for (t in ts) add(rL(t), dV[, t - (a - 1L), drop = FALSE], label)
    }
    invisible()
  }

  # lagged dependent variable: y dated t-2 and earlier
  gmm_diff(Y, 2L, "GMM (diff. eq.): lags of the outcome")
  if (sys) gmm_level(Y, 2L, "GMM (level eq.): lagged differences of the outcome")

  for (v in des$covariates) {
    Xv <- des$panel$X[[v]]
    cls <- des$cov_class[[v]]
    if (cls == "exogenous") {
      dX <- .diffmat(Xv)
      add(rD(tD), dX[, tD, drop = FALSE], "IV (diff. eq.): differenced covariates")
      if (sys && iv_level == "diff")
        add(rL(tL), dX[, tL, drop = FALSE], "IV (level eq.): differenced covariates")
      if (sys && iv_level == "level")
        add(rL(tL), Xv[, tL, drop = FALSE], "IV (level eq.): covariates in levels")
    } else {
      a <- if (cls == "predetermined") 1L else 2L
      gmm_diff(Xv, a, paste0("GMM (diff. eq.): lags of ", cls, " covariates"))
      if (sys) gmm_level(Xv, a, paste0("GMM (level eq.): differences of ", cls,
                                       " covariates"))
    }
  }

  if (sys) {
    add(rL(tL), matrix(1, n, mL), "IV (level eq.): constant and time dummies")
    for (s in td_s) add(rL(s), matrix(1, n, 1L),
                        "IV (level eq.): constant and time dummies")
  } else {
    for (s in td_s) {
      r <- rD(s); v <- matrix(1, n, 1L)
      if ((s + 1L) %in% tD) { r <- c(r, rD(s + 1L)); v <- cbind(v, -1) }
      add(r, v, "IV (diff. eq.): time dummies")
    }
  }

  n_spec <- length(specs)
  Z <- matrix(0, n * m, n_spec)
  for (j in seq_len(n_spec)) {
    sp <- specs[[j]]
    for (q in seq_along(sp$r)) {
      v <- sp$v[, q]
      v[is.na(v)] <- 0
      Z[rows(sp$r[q]), j] <- v
    }
  }
  Z[!okb, ] <- 0
  blocks <- vapply(specs, function(s) s$block, character(1))
  nz <- colSums(Z != 0) > 0
  Z <- Z[, nz, drop = FALSE]
  blocks <- blocks[nz]
  # Column scaling leaves every GMM quantity unchanged but keeps the weighting
  # matrices well conditioned when instruments live on very different scales.
  Z <- sweep(Z, 2L, sqrt(colSums(Z^2)), "/")
  n_z <- ncol(Z)
  if (n_z < k)
    stop("The model is under-identified: ", n_z, " instrument(s) for ", k,
         " parameter(s). Increase `maxlag` or use more periods.", call. = FALSE)

  # ---- first-step weighting matrix ---------------------------------------
  G <- diag(2, mD)
  if (mD > 1L) {
    idx <- cbind(seq_len(mD - 1L), seq_len(mD - 1L) + 1L)
    G[idx] <- -1
    G[idx[, 2:1, drop = FALSE]] <- -1
  }
  if (sys) {
    C <- matrix(0, mD, mL)
    for (t in tD) {
      C[rD(t), rL(t) - mD] <- 1
      C[rD(t), rL(t - 1L) - mD] <- -1
    }
    H <- rbind(cbind(G, C), cbind(t(C), diag(mL)))
  } else {
    H <- G
  }

  uid <- rep(seq_len(n), each = m)
  ZX <- crossprod(Z, Xb)
  Zy <- crossprod(Z, yb)
  HZ <- matrix(H %*% matrix(Z, nrow = m), n * m, n_z)
  W1 <- .ginv_sym(crossprod(Z, HZ))
  rm(HZ)
  rank_z <- attr(.ginv_sym(crossprod(Z)), "rank")
  if (rank_z < k)
    stop("The model is under-identified: the instrument matrix has rank ",
         rank_z, " for ", k, " parameter(s).", call. = FALSE)

  # ---- one-step -----------------------------------------------------------
  what <- "X'Z W Z'X (check for collinear regressors)"
  A1 <- .solve_reg(crossprod(ZX, W1 %*% ZX), what)
  b1 <- drop(A1 %*% crossprod(ZX, W1 %*% Zy))
  e1 <- yb - drop(Xb %*% b1)
  G1 <- rowsum(Z * e1, uid, reorder = FALSE)
  S1 <- crossprod(G1)
  V1 <- A1 %*% crossprod(ZX, W1 %*% S1 %*% W1 %*% ZX) %*% A1

  # ---- two-step with Windmeijer correction -------------------------------
  W2 <- .ginv_sym(S1)
  A2 <- .solve_reg(crossprod(ZX, W2 %*% ZX), what)
  b2 <- drop(A2 %*% crossprod(ZX, W2 %*% Zy))
  e2 <- yb - drop(Xb %*% b2)
  g2 <- crossprod(Z, e2)
  G2 <- rowsum(Z * e2, uid, reorder = FALSE)
  Dw <- matrix(0, k, k)
  pre <- A2 %*% crossprod(ZX, W2)
  W2g <- W2 %*% g2
  for (j in seq_len(k)) {
    Qj <- rowsum(Z * Xb[, j], uid, reorder = FALSE)
    dS <- -(crossprod(Qj, G1) + crossprod(G1, Qj))
    Dw[, j] <- -pre %*% (dS %*% W2g)
  }
  V2 <- A2 + Dw %*% A2 + A2 %*% t(Dw) + Dw %*% V1 %*% t(Dw)

  names(b1) <- names(b2) <- coef_names
  dimnames(V1) <- dimnames(V2) <- dimnames(A2) <- list(coef_names, coef_names)

  # ---- specification tests ------------------------------------------------
  is_d <- rep(c(rep(TRUE, mD), rep(FALSE, mL)), times = n)
  n_obs_d <- sum(okb & is_d)
  n_obs_l <- sum(okb & !is_d)
  hansen <- drop(crossprod(g2, W2g))
  g1 <- crossprod(Z, e1)
  # Sargan statistic of the one-step estimator, under i.i.d. errors:
  # Var(Z'e) = sigma_u^2 Z'HZ, with sigma_u^2 estimated from the differenced
  # residuals (whose variance is 2 sigma_u^2).
  sig2 <- sum(e1[is_d]^2) / (2 * n_obs_d)
  sargan <- drop(crossprod(g1, W1 %*% g1)) / sig2
  df_over <- rank_z - k

  ar <- function(order, e, Gi, A, W, V) {
    .ab_mtest(order, e, Xb, Gi, A, ZX, W, V, n, m, mD, mL, uid)
  }

  list(
    transformation = transformation, collapse = collapse, maxlag = maxlag,
    iv_level = iv_level, coef_names = coef_names, slopes = des$slopes,
    one = list(coef = b1, vcov = V1,
               ar1 = ar(1L, e1, G1, A1, W1, V1),
               ar2 = ar(2L, e1, G1, A1, W1, V1)),
    two = list(coef = b2, vcov = V2, vcov_uncorrected = A2,
               ar1 = ar(1L, e2, G2, A2, W2, V2),
               ar2 = ar(2L, e2, G2, A2, W2, V2)),
    hansen = hansen, sargan = sargan, df_over = df_over,
    n_instruments = rank_z, n_instrument_columns = n_z,
    instrument_blocks = table(factor(blocks, levels = unique(blocks))),
    n_obs = if (sys) n_obs_l else n_obs_d,
    n_obs_diff = n_obs_d, n_obs_level = n_obs_l,
    n_units = sum(tapply(okb, uid, any)),
    n_params = k
  )
}

# Arellano-Bond test for serial correlation of order `order` in the
# first-differenced residuals (Arellano & Bond 1991, eqs. 8-9), using the
# reported covariance matrix `V` of the coefficients.
#' @keywords internal
#' @noRd
.ab_mtest <- function(order, e, Xb, Gi, A, ZX, W, V, n, m, mD, mL, uid) {
  if (mD - order < 1L) return(c(statistic = NA_real_, p.value = NA_real_))
  eD <- matrix(e, nrow = m)[seq_len(mD), , drop = FALSE]      # mD x n
  w <- rbind(matrix(0, order, n), eD[seq_len(mD - order), , drop = FALSE])
  wv <- as.vector(rbind(w, matrix(0, mL, n)))
  num_i <- drop(rowsum(wv * e, uid, reorder = FALSE))
  EX <- crossprod(Xb, wv)
  ZVE <- crossprod(Gi, num_i)
  den <- sum(num_i^2) -
    2 * drop(crossprod(EX, A %*% crossprod(ZX, W %*% ZVE))) +
    drop(crossprod(EX, V %*% EX))
  if (!is.finite(den) || den <= 0)
    return(c(statistic = NA_real_, p.value = NA_real_))
  z <- sum(num_i) / sqrt(den)
  c(statistic = z, p.value = .pnorm2(z))
}
