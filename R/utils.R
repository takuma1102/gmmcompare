# Small internal helpers shared across the package.

# NULL-coalescing operator.
`%||%` <- function(a, b) if (is.null(a)) b else a

# Moore-Penrose inverse of a symmetric positive semi-definite matrix, with the
# numerical rank attached. Used for the GMM weighting matrices, which become
# singular as soon as instruments are collinear or outnumber the units.
#' @keywords internal
#' @noRd
.ginv_sym <- function(S, tol = sqrt(.Machine$double.eps)) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  top <- max(abs(e$values), 0)
  pos <- e$values > tol * top
  if (!any(pos)) {
    inv <- matrix(0, nrow(S), ncol(S))
    attr(inv, "rank") <- 0L
    return(inv)
  }
  V <- e$vectors[, pos, drop = FALSE]
  inv <- V %*% (t(V) / e$values[pos])
  attr(inv, "rank") <- sum(pos)
  inv
}

# Solve a small square system with an informative error on singularity.
#' @keywords internal
#' @noRd
.solve_reg <- function(A, what = "the regressor cross-product") {
  out <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(out) || any(!is.finite(out))) {
    stop("Singular system: ", what, " is not of full rank. ",
         "Check for collinear regressors (for example a covariate that only ",
         "varies over time together with `time_effects = TRUE`).",
         call. = FALSE)
  }
  out
}

# Shift the columns of an N x T matrix: column t of the result holds column
# t - l of the input (NA where t - l < 1).
#' @keywords internal
#' @noRd
.lagmat <- function(M, l = 1L) {
  n <- nrow(M); tt <- ncol(M)
  if (l == 0L) return(M)
  if (l >= tt) return(matrix(NA_real_, n, tt))
  cbind(matrix(NA_real_, n, l), M[, seq_len(tt - l), drop = FALSE])
}

# First difference along the time (column) dimension.
#' @keywords internal
#' @noRd
.diffmat <- function(M) M - .lagmat(M, 1L)

# Save / restore the RNG state so that `seed =` arguments do not leak into the
# user's session.
#' @keywords internal
#' @noRd
.seed_get <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
}

#' @keywords internal
#' @noRd
.seed_restore <- function(old) {
  if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", old, envir = globalenv())
  }
  invisible(NULL)
}

# Two-sided normal p-value.
#' @keywords internal
#' @noRd
.pnorm2 <- function(z) 2 * stats::pnorm(abs(z), lower.tail = FALSE)

# Display labels for the built-in methods.
#' @keywords internal
#' @noRd
.method_labels <- c(
  "OLS"    = "Pooled OLS",
  "FE"     = "Within (FE)",
  "DGMM"   = "Difference GMM",
  "DGMM-c" = "Difference GMM (collapsed)",
  "SGMM"   = "System GMM",
  "SGMM-c" = "System GMM (collapsed)",
  "BCMM"   = "Bias-corrected MM"
)

# Estimator family of a method, used for colouring.
#' @keywords internal
#' @noRd
.method_family <- function(method) {
  fam <- rep("Other", length(method))
  fam[method %in% c("OLS", "FE")] <- "Reference"
  fam[method %in% c("DGMM", "DGMM-c")] <- "Difference GMM"
  fam[method %in% c("SGMM", "SGMM-c")] <- "System GMM"
  fam[method %in% "BCMM"] <- "Bias-corrected MM"
  fam
}
