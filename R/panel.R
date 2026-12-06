# Reshaping a long panel into N x T matrices and building the regressor
# arrays shared by every estimator in the package.

# Map a time variable onto a regular index 1..T.
#
# Numeric time variables are placed on a regular grid whose step is the
# smallest gap between two observed values, so that a period missing for every
# unit still counts as a gap (2001, 2002, 2004 has T = 4, not 3). Non-numeric
# time variables are ordered and treated as consecutive periods.
#' @keywords internal
#' @noRd
.time_index <- function(tt) {
  if (inherits(tt, "Date") || inherits(tt, "POSIXt")) {
    stop("`time` must be a regularly spaced numeric period index ",
         "(e.g. the year), not a date-time object.", call. = FALSE)
  }
  if (is.numeric(tt)) {
    ut <- sort(unique(tt))
    if (length(ut) < 2L) {
      return(list(index = rep(1L, length(tt)), times = ut))
    }
    step <- min(diff(ut))
    pos <- (ut - ut[1L]) / step
    if (any(abs(pos - round(pos)) > 1e-8)) {
      stop("`time` is not regularly spaced: all gaps must be multiples of ",
           "the smallest gap (", format(step), ").", call. = FALSE)
    }
    n_t <- as.integer(round(max(pos))) + 1L
    list(index = as.integer(round((tt - ut[1L]) / step)) + 1L,
         times = ut[1L] + step * (seq_len(n_t) - 1L))
  } else {
    f <- if (is.factor(tt)) droplevels(tt) else factor(tt)
    list(index = as.integer(f), times = levels(f))
  }
}

# Long data frame -> list of N x T matrices.
#' @keywords internal
#' @noRd
.dpd_panel <- function(data, outcome, unit, time, covariates = NULL) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  data <- as.data.frame(data)
  for (arg in list(outcome, unit, time)) {
    if (!is.character(arg) || length(arg) != 1L)
      stop("`outcome`, `unit` and `time` must each be a single column name.",
           call. = FALSE)
  }
  covariates <- unique(as.character(covariates))
  vars <- c(outcome, unit, time, covariates)
  miss <- setdiff(vars, names(data))
  if (length(miss))
    stop("Column(s) not found in `data`: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  if (anyDuplicated(vars))
    stop("`outcome`, `unit`, `time` and the covariates must be distinct ",
         "columns.", call. = FALSE)
  for (v in c(outcome, covariates)) {
    if (!is.numeric(data[[v]]))
      stop("Column `", v, "` must be numeric.", call. = FALSE)
  }

  keep <- !is.na(data[[unit]]) & !is.na(data[[time]])
  if (!all(keep)) {
    warning(sum(!keep), " row(s) with a missing unit or time identifier were ",
            "dropped.", call. = FALSE)
    data <- data[keep, , drop = FALSE]
  }
  if (!nrow(data)) stop("`data` has no usable rows.", call. = FALSE)

  uf <- factor(data[[unit]])
  ui <- as.integer(uf)
  ti <- .time_index(data[[time]])
  if (anyDuplicated(cbind(ui, ti$index)))
    stop("`data` has duplicated unit-time rows; each unit may appear at most ",
         "once per period.", call. = FALSE)

  n <- nlevels(uf); n_t <- length(ti$times)
  to_mat <- function(v) {
    M <- matrix(NA_real_, n, n_t)
    M[cbind(ui, ti$index)] <- as.numeric(v)
    M
  }
  X <- lapply(covariates, function(v) to_mat(data[[v]]))
  names(X) <- covariates

  list(Y = to_mat(data[[outcome]]), X = X,
       units = levels(uf), times = ti$times, N = n, T = n_t,
       outcome = outcome, unit = unit, time = time, covariates = covariates)
}

# Build the level-equation regressors (lags of y, then covariates) and the
# availability mask. Everything downstream (differences, instruments, within
# transformation) is derived from this object.
#' @keywords internal
#' @noRd
.dpd_design <- function(panel, lags = 1L, time_effects = TRUE,
                        predetermined = NULL, endogenous = NULL) {
  if (!is.numeric(lags) || length(lags) != 1L || lags < 1 ||
      lags != round(lags))
    stop("`lags` must be a single positive integer.", call. = FALSE)
  p <- as.integer(lags)
  n <- panel$N; n_t <- panel$T
  if (n_t < p + 2L)
    stop("At least ", p + 2L, " time periods are needed for a model with ",
         p, " lag(s) of the outcome; the panel has ", n_t, ".", call. = FALSE)

  covs <- panel$covariates
  cls <- rep("exogenous", length(covs)); names(cls) <- covs
  bad <- setdiff(c(predetermined, endogenous), covs)
  if (length(bad))
    stop("`predetermined` / `endogenous` must be a subset of `covariates`; ",
         "not found: ", paste(bad, collapse = ", "), ".", call. = FALSE)
  if (length(intersect(predetermined, endogenous)))
    stop("A covariate cannot be both predetermined and endogenous.",
         call. = FALSE)
  cls[predetermined] <- "predetermined"
  cls[endogenous] <- "endogenous"

  lag_names <- paste0("L", seq_len(p), ".", panel$outcome)
  clash <- intersect(lag_names, covs)
  if (length(clash))
    stop("Covariate name(s) ", paste(clash, collapse = ", "), " clash with ",
         "the lags of the outcome, which are added automatically (see ",
         "`lags`). Drop or rename them.", call. = FALSE)
  slopes <- c(lag_names, covs)
  k_s <- length(slopes)
  RL <- array(NA_real_, c(n, n_t, k_s), dimnames = list(NULL, NULL, slopes))
  for (l in seq_len(p)) RL[, , l] <- .lagmat(panel$Y, l)
  for (j in seq_along(covs)) RL[, , p + j] <- panel$X[[j]]

  ok <- !is.na(panel$Y)
  for (j in seq_len(k_s)) ok <- ok & !is.na(RL[, , j])

  list(panel = panel, N = n, T = n_t, p = p,
       slopes = slopes, lag_names = lag_names, covariates = covs,
       cov_class = cls, RL = RL, okL = ok,
       time_effects = isTRUE(time_effects))
}

#' Add within-unit lags of panel variables
#'
#' Appends lagged copies of one or more columns to a long panel, respecting
#' the unit and time structure: the lag of an observation is the value of the
#' same unit `k` periods earlier, and is `NA` when that period is not observed.
#' Use it to prepare lagged covariates (for example `L1.w`) before passing
#' them to [gmm_compare()], [dpd_gmm()] or [bcmm()].
#'
#' @param data A long-format data frame.
#' @param vars Character vector of numeric columns to lag.
#' @param unit,time Names of the unit and time identifier columns. `time` must
#'   be regularly spaced (see [gmm_compare()]).
#' @param k Integer vector of lag orders (positive integers).
#' @return `data` with additional columns named `L<k>.<var>`, in the original
#'   row order.
#' @examples
#' df <- sim_dpd(N = 5, T = 4, seed = 1)
#' panel_lags(df, "x", unit = "id", time = "t", k = 1:2)
#' @export
panel_lags <- function(data, vars, unit, time, k = 1L) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  if (!is.numeric(k) || any(k < 1) || any(k != round(k)))
    stop("`k` must contain positive integers.", call. = FALSE)
  miss <- setdiff(c(vars, unit, time), names(data))
  if (length(miss))
    stop("Column(s) not found in `data`: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  if (anyNA(data[[unit]]) || anyNA(data[[time]]))
    stop("`unit` and `time` must not contain missing values.", call. = FALSE)
  ui <- as.integer(factor(data[[unit]]))
  ti <- .time_index(data[[time]])
  if (anyDuplicated(cbind(ui, ti$index)))
    stop("`data` has duplicated unit-time rows.", call. = FALSE)
  n <- max(ui); n_t <- length(ti$times)
  pos <- cbind(ui, ti$index)
  for (v in vars) {
    if (!is.numeric(data[[v]]))
      stop("Column `", v, "` must be numeric.", call. = FALSE)
    M <- matrix(NA_real_, n, n_t)
    M[pos] <- as.numeric(data[[v]])
    for (l in as.integer(k)) {
      data[[paste0("L", l, ".", v)]] <- .lagmat(M, l)[pos]
    }
  }
  data
}
