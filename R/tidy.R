# Coercing results -- including fits from other packages -- to the shared
# coefficient schema, and adding them to a comparison.

#' Coerce estimation results to the tidy coefficient table
#'
#' Converts a fitted model into the common coefficient schema used by
#' [gmm_compare()] (class `gmm_coef_tbl`), so that results obtained elsewhere
#' can be put next to the native estimators with [bind_gmm()].
#'
#' @param x An object to coerce: a fit from [dpd_gmm()] or [bcmm()], a
#'   `gmm_comparison`, a `pgmm` object from \pkg{plm}, a data frame, or any
#'   model object with `coef()` and `vcov()` methods.
#' @param method Label of the estimator in the `method` column. Defaults to
#'   the label stored in the object, or to its class.
#' @param terms Optional character vector of coefficient names to keep.
#'   Defaults to all coefficients (for `pgmm` objects: all except the time
#'   dummies).
#' @param rename Optional named character vector mapping coefficient names of
#'   `x` to the term names used in the comparison, e.g.
#'   `c("lag(n, 1)" = "L1.n")`. For `pgmm` objects, names of the form
#'   `lag(v, k)` are translated to `Lk.v` automatically, including the names
#'   that `plm` gives to several lags at once (`lag(v, 1:2)` becomes `L1.v`
#'   and `L2.v`).
#' @param conf_level Confidence level for the intervals.
#' @param robust For `pgmm` objects: if `TRUE` (default) use the robust
#'   covariance matrix (`plm::vcovHC()`, which applies the Windmeijer
#'   correction to two-step fits).
#' @param ... Passed to methods.
#' @return A `gmm_coef_tbl`: a data frame with columns `method`, `term`,
#'   `estimate`, `std.error`, `statistic`, `p.value`, `conf.low`, `conf.high`,
#'   `engine` and `note`.
#' @examples
#' df <- sim_dpd(N = 100, T = 6, seed = 1)
#' fit <- bcmm(df, "y", "id", "t", covariates = "x")
#' as_gmm_coef(fit)
#'
#' # Any table with `term`, `estimate` and `std.error` columns works too:
#' as_gmm_coef(data.frame(term = c("L1.y", "x"), estimate = c(0.48, 1.02),
#'                        std.error = c(0.05, 0.04)), method = "Stata")
#' @export
as_gmm_coef <- function(x, ...) UseMethod("as_gmm_coef")

#' @rdname as_gmm_coef
#' @export
as_gmm_coef.dpd_fit <- function(x, method = NULL, ...) {
  out <- x$coef_table
  if (!is.null(method)) out$method <- method
  out
}

#' @rdname as_gmm_coef
#' @export
as_gmm_coef.gmm_comparison <- function(x, ...) x$coef

#' @rdname as_gmm_coef
#' @export
as_gmm_coef.gmm_coef_tbl <- function(x, method = NULL, ...) {
  if (!is.null(method)) x$method <- method
  x
}

#' @rdname as_gmm_coef
#' @export
as_gmm_coef.data.frame <- function(x, method = NULL, conf_level = 0.95, ...) {
  .check_conf(conf_level)
  need <- c("term", "estimate")
  if (!all(need %in% names(x)))
    stop("A data frame needs at least the columns `term` and `estimate`.",
         call. = FALSE)
  x <- as.data.frame(x)
  n <- nrow(x)
  if (!is.null(method)) x$method <- method
  if (is.null(x$method)) x$method <- "external"
  if (is.null(x$std.error)) x$std.error <- NA_real_
  crit <- stats::qnorm(1 - (1 - conf_level) / 2)
  if (is.null(x$statistic)) x$statistic <- x$estimate / x$std.error
  if (is.null(x$p.value)) x$p.value <- .pnorm2(x$statistic)
  if (is.null(x$conf.low)) x$conf.low <- x$estimate - crit * x$std.error
  if (is.null(x$conf.high)) x$conf.high <- x$estimate + crit * x$std.error
  if (is.null(x$engine)) x$engine <- rep("external", n)
  if (is.null(x$note)) x$note <- rep(NA_character_, n)
  x$term <- as.character(x$term); x$method <- as.character(x$method)
  out <- x[, c(.coef_schema, setdiff(names(x), .coef_schema)), drop = FALSE]
  rownames(out) <- NULL
  class(out) <- c("gmm_coef_tbl", "data.frame")
  out
}

#' @rdname as_gmm_coef
#' @export
as_gmm_coef.pgmm <- function(x, method = NULL, terms = NULL, rename = NULL,
                             conf_level = 0.95, robust = TRUE, ...) {
  .check_conf(conf_level)
  if (!requireNamespace("plm", quietly = TRUE))
    stop("Package 'plm' is required to coerce `pgmm` objects.", call. = FALSE)
  b <- x$coefficients
  if (is.list(b)) b <- b[[length(b)]]
  V <- if (robust) plm::vcovHC(x) else x$vcov
  dimnames(V) <- list(names(b), names(b))
  keep <- terms %||% setdiff(names(b), x$args$namest)
  miss <- setdiff(keep, names(b))
  if (length(miss))
    stop("Coefficient(s) not found: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  sys <- identical(x$args$transformation, "ld")
  method <- method %||% paste0("pgmm (", if (sys) "system" else "difference", ")")
  out <- .coef_rows(method, b, V, keep, conf_level, engine = "plm")
  out$term <- .pgmm_terms(out$term)
  .rename_terms(out, rename)
}

# Translate plm's names of lagged regressors to the `Lk.v` convention:
# `lag(v, 2)` -> `L2.v`; `lag(v, 1:2)` is named `lag(v, 1:2)1` and
# `lag(v, 1:2)2` by plm, the suffix being the lag; a lag of zero is the
# variable itself.
#' @keywords internal
#' @noRd
.pgmm_terms <- function(term) {
  one <- "^lag\\(([^,]+), (\\d+)\\)$"
  many <- "^lag\\(([^,]+), .+\\)(\\d+)$"
  hit <- grepl(one, term) | grepl(many, term)
  out <- sub(many, "L\\2.\\1", sub(one, "L\\2.\\1", term))
  out[hit] <- sub("^L0\\.", "", out[hit])
  out
}

#' @rdname as_gmm_coef
#' @export
as_gmm_coef.default <- function(x, method = NULL, terms = NULL, rename = NULL,
                                conf_level = 0.95, ...) {
  .check_conf(conf_level)
  b <- tryCatch(stats::coef(x), error = function(e) NULL)
  V <- tryCatch(stats::vcov(x), error = function(e) NULL)
  if (!is.numeric(b) || is.null(names(b)) || !is.matrix(V))
    stop("Cannot coerce an object of class '", class(x)[1L],
         "': it needs coef() and vcov() methods returning a named vector ",
         "and a matrix.", call. = FALSE)
  dimnames(V) <- list(names(b), names(b))
  keep <- terms %||% names(b)
  miss <- setdiff(keep, names(b))
  if (length(miss))
    stop("Coefficient(s) not found: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  out <- .coef_rows(method %||% class(x)[1L], b, V, keep, conf_level,
                    engine = class(x)[1L])
  .rename_terms(out, rename)
}

#' @keywords internal
#' @noRd
.rename_terms <- function(tbl, rename) {
  if (is.null(rename)) return(tbl)
  if (is.null(names(rename)) || !is.character(rename))
    stop("`rename` must be a named character vector.", call. = FALSE)
  hit <- match(tbl$term, names(rename))
  tbl$term[!is.na(hit)] <- unname(rename[hit[!is.na(hit)]])
  tbl
}

# Diagnostics row for an external object (filled in where we know how).
#' @keywords internal
#' @noRd
.diag_external <- function(x, method) {
  if (inherits(x, "dpd_fit")) {
    d <- x$diagnostics; d$method <- method
    return(d)
  }
  if (inherits(x, "gmm_comparison")) {
    d <- as.data.frame(x$diagnostics)
    d <- d[d$method == method, , drop = FALSE]
    if (nrow(d) == 1L) return(d)
  }
  if (inherits(x, "pgmm") && requireNamespace("plm", quietly = TRUE)) {
    two <- is.list(x$coefficients)
    sys <- identical(x$args$transformation, "ld")
    k <- length(if (two) x$coefficients[[2L]] else x$coefficients)
    stat <- function(expr) tryCatch(expr, error = function(e) NULL,
                                    warning = function(w) NULL)
    vv <- stat(plm::vcovHC(x))
    m <- function(order) {
      t <- if (is.null(vv)) NULL else stat(plm::mtest(x, order = order, vcov = vv))
      if (is.null(t)) c(NA_real_, NA_real_)
      else c(unname(t$statistic), unname(t$p.value))
    }
    # The Hansen statistic is the criterion of the two-step estimator, which
    # a one-step fit does not carry.
    s <- if (two) stat(plm::sargan(x, "twosteps")) else NULL
    # Observations as counted for the native estimators: the differenced
    # equation for difference GMM, the level equation for system GMM. plm
    # stacks the differenced rows on top of the level rows, of which there is
    # one more.
    n_obs <- sum(vapply(x$model, function(mm) {
      live <- rowSums(abs(mm)) > 0
      if (sys && nrow(mm) %% 2L == 1L)
        live <- live[seq.int((nrow(mm) + 1L) %/% 2L, nrow(mm))]
      sum(live)
    }, numeric(1)))
    return(.diag_row(method,
                     paste0("plm::pgmm, ", if (sys) "system" else "difference",
                            " GMM, ", if (two) "two-step" else "one-step"),
                     n_obs = n_obs, n_units = length(x$model),
                     n_instruments = ncol(x$W[[1L]]),
                     hansen = if (is.null(s)) NA_real_ else unname(s$statistic),
                     hansen_df = ncol(x$W[[1L]]) - k,
                     ar1 = m(1L), ar2 = m(2L)))
  }
  .diag_row(method, class(x)[1L])
}

#' Add external results to a comparison
#'
#' Appends results that were not produced by [gmm_compare()] -- for example a
#' `plm::pgmm()` fit, or coefficients copied from Stata -- to an existing
#' comparison, so that they appear in the same table and figure.
#'
#' @param x A `gmm_comparison` from [gmm_compare()].
#' @param ... Objects to add, each coerced with [as_gmm_coef()]. Named
#'   arguments use the name as the method label.
#' @param conf_level Confidence level used when coercing; defaults to the one
#'   of `x`.
#' @return The `gmm_comparison` `x` with additional rows in `coef` and
#'   `diagnostics`. Specification tests are carried over from fits of this
#'   package, filled in for `pgmm` objects (the Hansen test for two-step fits
#'   only, as a one-step `pgmm` fit does not carry the two-step criterion) and
#'   left `NA` for other external results.
#' @examples
#' df <- sim_dpd(N = 100, T = 6, seed = 1)
#' cmp <- gmm_compare(df, "y", "id", "t", covariates = "x",
#'                    methods = c("DGMM-c", "BCMM"))
#' stata <- data.frame(term = c("L1.y", "x"), estimate = c(0.48, 1.02),
#'                     std.error = c(0.05, 0.04))
#' bind_gmm(cmp, "Stata xtdpdbc" = stata)
#' @export
bind_gmm <- function(x, ..., conf_level = NULL) {
  if (!inherits(x, "gmm_comparison"))
    stop("`x` must be a `gmm_comparison` from gmm_compare().", call. = FALSE)
  dots <- list(...)
  if (!length(dots)) return(x)
  cl <- .check_conf(conf_level %||% x$spec$conf_level)
  nms <- names(dots) %||% rep("", length(dots))
  for (i in seq_along(dots)) {
    obj <- dots[[i]]
    args <- list(obj)
    if (nzchar(nms[i])) args$method <- nms[i]
    if (!inherits(obj, c("dpd_fit", "gmm_comparison", "gmm_coef_tbl")))
      args$conf_level <- cl
    tbl <- as.data.frame(do.call(as_gmm_coef, args))
    tbl <- tbl[, .coef_schema, drop = FALSE]
    dup <- intersect(unique(tbl$method), unique(x$coef$method))
    if (length(dup))
      stop("Method label(s) already present in the comparison: ",
           paste(dup, collapse = ", "), ". Supply a different name.",
           call. = FALSE)
    x$coef <- rbind(as.data.frame(x$coef), tbl)
    for (meth in unique(tbl$method)) {
      x$diagnostics <- rbind(as.data.frame(x$diagnostics),
                             as.data.frame(.diag_external(obj, meth)))
    }
  }
  rownames(x$coef) <- NULL; rownames(x$diagnostics) <- NULL
  class(x$coef) <- c("gmm_coef_tbl", "data.frame")
  class(x$diagnostics) <- c("gmm_diag_tbl", "data.frame")
  x
}
