# Comparison harness: run several dynamic panel estimators on the SAME data
# and return them on one tidy schema.

.known_methods <- c("OLS", "FE", "DGMM", "DGMM-c", "SGMM", "SGMM-c", "BCMM")

#' @keywords internal
#' @noRd
.resolve_methods <- function(methods, exclude, reference) {
  methods <- unique(as.character(methods))
  bad <- setdiff(methods, .known_methods)
  if (length(bad))
    stop("Unknown method(s): ", paste(bad, collapse = ", "),
         ". Choose from: ", paste(.known_methods, collapse = ", "), ".",
         call. = FALSE)
  if (isTRUE(reference)) methods <- union(c("OLS", "FE"), methods)
  if (!is.null(exclude)) {
    unk <- setdiff(exclude, .known_methods)
    if (length(unk))
      warning("Ignoring unknown method(s) in `exclude`: ",
              paste(unk, collapse = ", "), ".", call. = FALSE)
    methods <- setdiff(methods, exclude)
  }
  if (!length(methods)) stop("No methods left to run.", call. = FALSE)
  methods
}

#' Compare difference GMM, system GMM, collapsed GMM and bias-corrected MM
#'
#' Runs a set of estimators for the linear dynamic panel model
#' \deqn{y_{it} = \sum_{l=1}^{p} \alpha_l y_{i,t-l} + x_{it}'\beta + \delta_t +
#'   \mu_i + u_{it}}
#' on a single long panel and returns their coefficients, standard errors and
#' specification tests on a common tidy schema, so the estimators can be
#' compared side by side in one table ([gmm_table()]) and one figure
#' ([autoplot.gmm_comparison()]).
#'
#' @details
#' The available methods are
#'
#' | `methods` | Estimator |
#' | --- | --- |
#' | `"DGMM"` | difference GMM (Arellano--Bond), full instrument set |
#' | `"DGMM-c"` | difference GMM with collapsed instruments |
#' | `"SGMM"` | system GMM (Blundell--Bond), full instrument set |
#' | `"SGMM-c"` | system GMM with collapsed instruments |
#' | `"BCMM"` | bias-corrected method of moments (Breitung, Kripfganz and Hayakawa 2022) |
#' | `"OLS"` | pooled OLS in levels (reference) |
#' | `"FE"` | within / fixed-effects estimator (reference) |
#'
#' All of them are computed natively by this package from the same reshaped
#' panel, with the same regressors and time effects; see [dpd_gmm()] and
#' [bcmm()] for the estimators themselves. Pooled OLS and the within estimator
#' are included as reference points because, with a positive autoregressive
#' coefficient, they are biased in opposite directions (upwards and downwards
#' respectively), so a credible estimate of the coefficient on the lagged
#' outcome is expected to lie between them (Bond 2002).
#'
#' A method that fails (for example because the model is under-identified for
#' it) is reported with `NA` estimates and the error message in the `note`
#' column; the remaining methods still run.
#'
#' The estimators use slightly different samples by construction: difference
#' GMM uses the first-differenced equation (one period fewer per unit), while
#' system GMM, BCMM, OLS and FE use the level equation. The number of
#' observations of each is reported in the diagnostics.
#'
#' @inheritParams dpd_gmm
#' @param methods Character vector of methods to run; any of `"DGMM"`,
#'   `"DGMM-c"`, `"SGMM"`, `"SGMM-c"`, `"BCMM"`, `"OLS"` and `"FE"`.
#' @param exclude Optional character vector of methods to drop (after the
#'   defaults and `reference` are applied).
#' @param reference If `TRUE` (default), also run pooled OLS and the within
#'   estimator as reference points.
#' @param verbose If `TRUE`, print a message before each method runs.
#' @return An object of class `gmm_comparison`: a list with
#' \describe{
#'   \item{`coef`}{the tidy coefficient table (class `gmm_coef_tbl`), one row
#'     per method and slope coefficient, with columns `method`, `term`,
#'     `estimate`, `std.error`, `statistic`, `p.value`, `conf.low`,
#'     `conf.high`, `engine` and `note`;}
#'   \item{`diagnostics`}{one row per method (class `gmm_diag_tbl`): numbers
#'     of observations, units and instruments, the Hansen and Sargan tests of
#'     the overidentifying restrictions, and the tests for first- and
#'     second-order serial correlation in the differenced residuals;}
#'   \item{`fits`}{the fitted `dpd_fit` objects by method;}
#'   \item{`spec`, `panel`}{the model specification and panel dimensions.}
#' }
#' @references
#' Bond, S. R. (2002). Dynamic panel data models: a guide to micro data
#' methods and practice. *Portuguese Economic Journal*, 1(2), 141--162.
#' \doi{10.1007/s10258-002-0009-9}
#'
#' Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected method
#' of moments estimators for dynamic panel data models. *Econometrics and
#' Statistics*, 24, 116--132. \doi{10.1016/j.ecosta.2021.07.001}
#' @seealso [dpd_gmm()], [bcmm()], [gmm_table()], [autoplot.gmm_comparison()],
#'   [long_run()], [gmm_lag_sensitivity()]
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' cmp <- gmm_compare(df, outcome = "y", unit = "id", time = "t",
#'                    covariates = "x")
#' cmp
#' cmp$coef
#' cmp$diagnostics
#' @export
gmm_compare <- function(data, outcome, unit, time, covariates = NULL,
                        predetermined = NULL, endogenous = NULL, lags = 1L,
                        methods = c("DGMM", "DGMM-c", "SGMM", "SGMM-c", "BCMM"),
                        exclude = NULL, reference = TRUE,
                        time_effects = TRUE, step = c("two", "one"),
                        maxlag = Inf, iv_level = c("diff", "level", "none"),
                        conf_level = 0.95, verbose = FALSE) {
  step <- match.arg(step)
  iv_level <- match.arg(iv_level)
  .check_conf(conf_level)
  methods <- .resolve_methods(methods, exclude, reference)

  panel <- .dpd_panel(data, outcome, unit, time, covariates)
  des <- .dpd_design(panel, lags, time_effects, predetermined, endogenous)

  run <- function(meth) {
    switch(meth,
      "OLS" = .fit_ref(des, "OLS", conf_level),
      "FE" = .fit_ref(des, "FE", conf_level),
      "DGMM" = .fit_gmm(des, "d", FALSE, step, maxlag, iv_level, conf_level),
      "DGMM-c" = .fit_gmm(des, "d", TRUE, step, maxlag, iv_level, conf_level),
      "SGMM" = .fit_gmm(des, "ld", FALSE, step, maxlag, iv_level, conf_level),
      "SGMM-c" = .fit_gmm(des, "ld", TRUE, step, maxlag, iv_level, conf_level),
      "BCMM" = .fit_bcmm(des, conf_level))
  }

  fits <- list()
  coef_rows <- list()
  diag_rows <- list()
  for (meth in methods) {
    if (verbose) message("Running ", meth, " ...")
    fit <- tryCatch(run(meth), error = function(e) e)
    if (inherits(fit, "error")) {
      msg <- conditionMessage(fit)
      message("  ", meth, " failed: ", msg)
      na <- stats::setNames(rep(NA_real_, length(des$slopes)), des$slopes)
      V <- diag(NA_real_, length(des$slopes))
      dimnames(V) <- list(des$slopes, des$slopes)
      coef_rows[[meth]] <- .coef_rows(meth, na, V, des$slopes, conf_level,
                                      note = msg)
      diag_rows[[meth]] <- .diag_row(meth, unname(.method_labels[meth]),
                                     note = msg)
    } else {
      fits[[meth]] <- fit
      coef_rows[[meth]] <- fit$coef_table
      diag_rows[[meth]] <- fit$diagnostics
    }
  }

  coef <- do.call(rbind, coef_rows)
  rownames(coef) <- NULL
  class(coef) <- c("gmm_coef_tbl", "data.frame")
  diagnostics <- do.call(rbind, diag_rows)
  rownames(diagnostics) <- NULL
  class(diagnostics) <- c("gmm_diag_tbl", "data.frame")

  obs <- !is.na(panel$Y)
  structure(
    list(coef = coef, diagnostics = diagnostics, fits = fits,
         spec = list(outcome = outcome, unit = unit, time = time,
                     covariates = des$covariates, cov_class = des$cov_class,
                     lags = des$p, lag_terms = des$lag_names,
                     terms = des$slopes, time_effects = des$time_effects,
                     step = step, maxlag = maxlag, iv_level = iv_level,
                     conf_level = conf_level, methods = methods),
         panel = list(n_units = panel$N, n_periods = panel$T,
                      n_obs = sum(obs), balanced = all(obs)),
         call = match.call()),
    class = "gmm_comparison"
  )
}

#' @export
print.gmm_comparison <- function(x, digits = 3, ...) {
  s <- x$spec; p <- x$panel
  cat("Dynamic panel estimator comparison\n")
  cat(sprintf("  outcome: %s | units: %d | periods: %d (%s) | lags: %d | time effects: %s\n",
              s$outcome, p$n_units, p$n_periods,
              if (p$balanced) "balanced" else "unbalanced", s$lags,
              if (s$time_effects) "yes" else "no"))
  if (any(grepl("GMM", x$coef$method))) {
    cat(sprintf("  GMM: %s\n", if (s$step == "two")
      "two-step, Windmeijer-corrected standard errors"
      else "one-step, cluster-robust standard errors"))
  }
  cat("\n")
  print(gmm_table(x, digits = digits), ...)
  notes <- x$diagnostics[!is.na(x$diagnostics$note), c("method", "note")]
  if (nrow(notes)) {
    cat("\nNotes:\n")
    cat(paste0("  ", notes$method, ": ", notes$note, collapse = "\n"), "\n")
  }
  invisible(x)
}

#' @export
print.gmm_coef_tbl <- function(x, digits = 4, ...) {
  print.data.frame(.fmt_doubles(x, digits), row.names = FALSE, ...)
  invisible(x)
}

#' @export
print.gmm_diag_tbl <- function(x, digits = 3, ...) {
  print.data.frame(.fmt_doubles(x, digits), row.names = FALSE, ...)
  invisible(x)
}

# Fixed-notation copy of a table for printing (no scientific notation for
# small p-values; missing values shown as blanks).
#' @keywords internal
#' @noRd
.fmt_doubles <- function(x, digits) {
  df <- as.data.frame(x)
  num <- vapply(df, is.double, logical(1))
  df[num] <- lapply(df[num], function(v) {
    ifelse(is.na(v), "", formatC(v, format = "f", digits = digits))
  })
  chr <- vapply(df, is.character, logical(1))
  df[chr] <- lapply(df[chr], function(v) ifelse(is.na(v), "", v))
  # an empty note column only adds width
  if (!is.null(x[["note"]]) && all(is.na(x[["note"]]))) df$note <- NULL
  df
}

#' Side-by-side regression table of a comparison
#'
#' Arranges the results of [gmm_compare()] as a conventional regression
#' table: one column per method, coefficient estimates with standard errors
#' in parentheses underneath, followed by the sample sizes, the instrument
#' count and the p-values of the specification tests.
#'
#' @param x A `gmm_comparison` from [gmm_compare()].
#' @param digits Number of decimal places.
#' @param stars If `TRUE`, append significance stars (`*` 10%, `**` 5%,
#'   `***` 1%, two-sided) to the estimates.
#' @param diagnostics If `TRUE` (default), append the diagnostics rows.
#' @return A character `data.frame` of class `gmm_table` whose first column
#'   `term` holds the row labels and whose remaining columns are the methods.
#'   It can be passed to `knitr::kable()` or written to a file.
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
#' gmm_table(cmp, stars = TRUE)
#' @export
gmm_table <- function(x, digits = 3, stars = FALSE, diagnostics = TRUE) {
  if (!inherits(x, "gmm_comparison"))
    stop("`x` must be a `gmm_comparison` from gmm_compare().", call. = FALSE)
  co <- as.data.frame(x$coef)
  methods <- unique(co$method)
  terms <- unique(co$term)
  fnum <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = digits))
  star <- function(p) {
    ifelse(is.na(p), "", ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                                         ifelse(p < 0.1, "*", ""))))
  }
  cell <- function(meth, term, what) {
    r <- co[co$method == meth & co$term == term, , drop = FALSE]
    if (!nrow(r) || is.na(r$estimate[1L])) return("")
    if (what == "est")
      paste0(fnum(r$estimate[1L]), if (stars) star(r$p.value[1L]) else "")
    else if (is.na(r$std.error[1L])) "" else paste0("(", fnum(r$std.error[1L]), ")")
  }
  rows <- list()
  for (term in terms) {
    rows[[length(rows) + 1L]] <- c(term, vapply(methods, cell, "", term = term, what = "est"))
    rows[[length(rows) + 1L]] <- c("", vapply(methods, cell, "", term = term, what = "se"))
  }
  if (diagnostics) {
    d <- as.data.frame(x$diagnostics)
    d <- d[match(methods, d$method), , drop = FALSE]
    fint <- function(v) ifelse(is.na(v), "", formatC(v, format = "d", big.mark = ""))
    rows <- c(rows, list(
      c("Observations", fint(d$n_obs)),
      c("Units", fint(d$n_units)),
      c("Instruments", fint(d$n_instruments)),
      c("Hansen J (p)", fnum(d$hansen_p)),
      c("AR(1) (p)", fnum(d$ar1_p)),
      c("AR(2) (p)", fnum(d$ar2_p))
    ))
  }
  out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(out) <- c("term", methods)
  rownames(out) <- NULL
  attr(out, "n_coef_rows") <- 2L * length(terms)
  class(out) <- c("gmm_table", "data.frame")
  out
}

#' @export
print.gmm_table <- function(x, ...) {
  df <- as.data.frame(x)
  n_coef <- attr(x, "n_coef_rows") %||% nrow(df)
  w <- vapply(names(df), function(nm) max(nchar(c(nm, df[[nm]])), na.rm = TRUE),
              numeric(1))
  line <- function(v) {
    cells <- c(formatC(v[1L], width = -w[1L]),
               mapply(function(s, wd) formatC(s, width = wd), v[-1L], w[-1L]))
    paste(cells, collapse = "  ")
  }
  cat(line(names(df)), "\n", sep = "")
  rule <- strrep("-", sum(w) + 2L * (length(w) - 1L))
  cat(rule, "\n", sep = "")
  for (i in seq_len(nrow(df))) {
    if (i == n_coef + 1L) cat(rule, "\n", sep = "")
    cat(line(unlist(df[i, ], use.names = FALSE)), "\n", sep = "")
  }
  invisible(x)
}

#' Long-run effects and persistence
#'
#' Computes, for each estimator, the sum of the autoregressive coefficients
#' (the persistence of the outcome) and the long-run effect of each covariate,
#' \eqn{\beta_k / (1 - \sum_l \alpha_l)}, with delta-method standard errors.
#'
#' @param x A `gmm_comparison` from [gmm_compare()], or a single fit from
#'   [dpd_gmm()] or [bcmm()].
#' @param conf_level Confidence level; defaults to the one used for `x`.
#' @return A `gmm_coef_tbl` with one row per method and quantity. The term
#'   `"persistence"` is the sum of the autoregressive coefficients; the terms
#'   `"<covariate> (long-run)"` are the long-run effects.
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
#' long_run(cmp)   # the true long-run effect is 1 / (1 - 0.5) = 2
#' @export
long_run <- function(x, conf_level = NULL) {
  fits <- if (inherits(x, "gmm_comparison")) x$fits
  else if (inherits(x, "dpd_fit")) stats::setNames(list(x), x$method)
  else stop("`x` must be a `gmm_comparison` or a `dpd_fit`.", call. = FALSE)
  rows <- lapply(fits, function(f) {
    cl <- .check_conf(conf_level %||% f$conf_level)
    b <- f$coefficients; V <- f$vcov
    lt <- f$lag_terms; cv <- setdiff(f$terms, lt)
    if (anyNA(b[f$terms])) return(NULL)
    a <- sum(b[lt])
    est <- c(persistence = a)
    Jm <- matrix(0, 1L + length(cv), length(f$terms),
                 dimnames = list(NULL, f$terms))
    Jm[1L, lt] <- 1
    for (j in seq_along(cv)) {
      est[paste0(cv[j], " (long-run)")] <- b[cv[j]] / (1 - a)
      Jm[1L + j, cv[j]] <- 1 / (1 - a)
      Jm[1L + j, lt] <- b[cv[j]] / (1 - a)^2
    }
    Vd <- Jm %*% V[f$terms, f$terms, drop = FALSE] %*% t(Jm)
    dimnames(Vd) <- list(names(est), names(est))
    .coef_rows(f$method, est, Vd, names(est), cl)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) stop("No fitted estimators to summarise.", call. = FALSE)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  class(out) <- c("gmm_coef_tbl", "data.frame")
  out
}
