# User-facing single estimators and the shared `dpd_fit` object.

# ---- tidy schema ------------------------------------------------------------

# Canonical column order of the coefficient table (class `gmm_coef_tbl`).
.coef_schema <- c("method", "term", "estimate", "std.error", "statistic",
                  "p.value", "conf.low", "conf.high", "engine", "note")

# Canonical column order of the diagnostics table (class `gmm_diag_tbl`).
.diag_schema <- c("method", "estimator", "n_obs", "n_units", "n_instruments",
                  "hansen", "hansen_df", "hansen_p", "sargan", "sargan_p",
                  "ar1", "ar1_p", "ar2", "ar2_p", "note")

#' @keywords internal
#' @noRd
.coef_rows <- function(method, coef, vcov, terms, conf_level,
                       engine = "gmmcompare", note = NA_character_) {
  est <- unname(coef[terms])
  se <- sqrt(pmax(unname(diag(vcov)[terms]), 0))
  se[!is.finite(est)] <- NA_real_
  z <- est / se
  crit <- stats::qnorm(1 - (1 - conf_level) / 2)
  out <- data.frame(
    method = method, term = terms, estimate = est, std.error = se,
    statistic = z, p.value = .pnorm2(z),
    conf.low = est - crit * se, conf.high = est + crit * se,
    engine = engine, note = note, stringsAsFactors = FALSE
  )
  class(out) <- c("gmm_coef_tbl", "data.frame")
  out
}

#' @keywords internal
#' @noRd
.diag_row <- function(method, estimator, n_obs = NA_integer_,
                      n_units = NA_integer_, n_instruments = NA_integer_,
                      hansen = NA_real_, hansen_df = NA_integer_,
                      sargan = NA_real_, ar1 = NULL, ar2 = NULL,
                      note = NA_character_) {
  pchi <- function(x, df) {
    if (is.na(x) || is.na(df) || df <= 0) NA_real_
    else stats::pchisq(x, df, lower.tail = FALSE)
  }
  ar1 <- ar1 %||% c(NA_real_, NA_real_)
  ar2 <- ar2 %||% c(NA_real_, NA_real_)
  if (!is.na(hansen_df) && hansen_df <= 0) {
    hansen <- NA_real_; sargan <- NA_real_
  }
  out <- data.frame(
    method = method, estimator = estimator,
    n_obs = as.integer(n_obs), n_units = as.integer(n_units),
    n_instruments = as.integer(n_instruments),
    hansen = hansen, hansen_df = as.integer(hansen_df),
    hansen_p = pchi(hansen, hansen_df),
    sargan = sargan, sargan_p = pchi(sargan, hansen_df),
    ar1 = unname(ar1[1L]), ar1_p = unname(ar1[2L]),
    ar2 = unname(ar2[1L]), ar2_p = unname(ar2[2L]),
    note = note, stringsAsFactors = FALSE
  )
  class(out) <- c("gmm_diag_tbl", "data.frame")
  out
}

#' @keywords internal
#' @noRd
.check_conf <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1)
    stop("`conf_level` must be a single number strictly between 0 and 1.",
         call. = FALSE)
  conf_level
}

# Note attached to estimators that rely on strict exogeneity when the user
# declared some covariates predetermined or endogenous.
#' @keywords internal
#' @noRd
.exog_note <- function(des) {
  bad <- names(des$cov_class)[des$cov_class != "exogenous"]
  if (!length(bad)) return(NA_character_)
  paste0("treats ", paste(bad, collapse = ", "), " as strictly exogenous")
}

# ---- internal constructors (take a prepared design) -------------------------

#' @keywords internal
#' @noRd
.new_fit <- function(method, estimator, coef, vcov, des, conf_level,
                     diagnostics, details = list(), note = NA_character_,
                     subclass = NULL) {
  structure(
    list(method = method, estimator = estimator, engine = "gmmcompare",
         coefficients = coef, vcov = vcov, terms = des$slopes,
         lag_terms = des$lag_names, conf_level = conf_level,
         coef_table = .coef_rows(method, coef, vcov, des$slopes, conf_level,
                                 note = note),
         diagnostics = diagnostics, details = details,
         spec = list(outcome = des$panel$outcome, unit = des$panel$unit,
                     time = des$panel$time, covariates = des$covariates,
                     cov_class = des$cov_class, lags = des$p,
                     time_effects = des$time_effects)),
    class = c(subclass, "dpd_fit")
  )
}

#' @keywords internal
#' @noRd
.gmm_method <- function(transformation, collapse) {
  paste0(if (transformation == "d") "DGMM" else "SGMM", if (collapse) "-c" else "")
}

#' @keywords internal
#' @noRd
.fit_gmm <- function(des, transformation, collapse, step, maxlag, iv_level,
                     conf_level, method = NULL) {
  eng <- .gmm_engine(des, transformation, collapse = collapse, maxlag = maxlag,
                     iv_level = iv_level)
  res <- if (step == "two") eng$two else eng$one
  method <- method %||% .gmm_method(transformation, collapse)
  estimator <- paste0(
    if (transformation == "d") "Difference GMM" else "System GMM",
    if (collapse) " (collapsed)" else "",
    if (step == "two") ", two-step" else ", one-step")
  note <- if (eng$n_instruments > eng$n_units)
    "more instruments than units" else NA_character_
  diag <- .diag_row(method, estimator, eng$n_obs, eng$n_units,
                    eng$n_instruments, eng$hansen, eng$df_over, eng$sargan,
                    res$ar1, res$ar2, note)
  eng$step <- step
  .new_fit(method, estimator, res$coef, res$vcov, des, conf_level, diag,
           details = eng, subclass = "dpd_gmm")
}

#' @keywords internal
#' @noRd
.fit_bcmm <- function(des, conf_level, control = list()) {
  eng <- do.call(.bcmm_engine, c(list(des), control))
  note <- .exog_note(des)
  if (!eng$valid_root) {
    fail <- if (eng$converged)
      "no solution satisfying the second-order condition was found"
    else if (eng$no_solution)
      "the moment equations appear to have no solution in this sample"
    else "the moment equations did not converge"
    note <- if (is.na(note)) fail else paste(fail, note, sep = "; ")
  }
  estimator <- "Bias-corrected method of moments (fixed effects)"
  diag <- .diag_row("BCMM", estimator, eng$n_obs, eng$n_units,
                    ar1 = eng$ar1, ar2 = eng$ar2, note = note)
  .new_fit("BCMM", estimator, eng$coef, eng$vcov, des, conf_level, diag,
           details = eng, note = note, subclass = "bcmm")
}

#' @keywords internal
#' @noRd
.fit_ref <- function(des, which = c("OLS", "FE"), conf_level) {
  which <- match.arg(which)
  eng <- if (which == "OLS") .ols_engine(des) else .fe_engine(des)
  estimator <- if (which == "OLS") "Pooled OLS (levels)"
  else "Within estimator (fixed effects)"
  note <- .exog_note(des)
  diag <- .diag_row(which, estimator, eng$n_obs, eng$n_units, note = note)
  .new_fit(which, estimator, eng$coef, eng$vcov, des, conf_level, diag,
           details = eng, note = note, subclass = "dpd_ref")
}

# ---- exported estimators ----------------------------------------------------

#' Difference and system GMM for linear dynamic panel models
#'
#' Native implementation of the Arellano--Bond (1991) difference GMM estimator
#' and the Arellano--Bover (1995) / Blundell--Bond (1998) system GMM estimator
#' for
#' \deqn{y_{it} = \sum_{l=1}^{p} \alpha_l y_{i,t-l} + x_{it}'\beta + \delta_t +
#'   \mu_i + u_{it},}
#' with full or collapsed instrument sets (Roodman 2009), one-step robust or
#' two-step standard errors with the Windmeijer (2005) correction, the Hansen
#' and Sargan tests of the overidentifying restrictions, and the
#' Arellano--Bond tests for serial correlation.
#'
#' @details
#' **Equations and instruments.** The differenced equation is used for periods
#' \eqn{p+2, \dots, T}; system GMM adds the level equation for periods
#' \eqn{p+1, \dots, T}. Missing observations are handled by zeroing the
#' corresponding rows, so unbalanced panels are supported.
#'
#' * *Lagged outcome*: levels dated \eqn{t-2} and earlier (up to `maxlag`)
#'   instrument the differenced equation; the lagged difference
#'   \eqn{\Delta y_{i,t-1}} instruments the level equation.
#' * *Strictly exogenous covariates* (`covariates`): \eqn{\Delta x_{it}} is a
#'   standard instrument for the differenced equation. For the level equation
#'   see `iv_level`.
#' * *Predetermined* / *endogenous covariates*: levels dated \eqn{t-1} /
#'   \eqn{t-2} and earlier instrument the differenced equation;
#'   \eqn{\Delta x_{it}} / \eqn{\Delta x_{i,t-1}} instruments the level
#'   equation.
#' * *Time effects*: period dummies are included as regressors and instrument
#'   themselves (in the level equation for system GMM, where a constant is
#'   also included).
#'
#' With `collapse = FALSE` every GMM-type instrument gets a separate column
#' per period; with `collapse = TRUE` there is one column per lag distance,
#' which keeps the instrument count linear in \eqn{T}.
#'
#' **Weighting.** The one-step weighting matrix uses the first-difference
#' covariance structure of i.i.d. errors (the matrix `H` of Arellano and Bond;
#' for system GMM the "full" variant that also carries the covariances between
#' differenced and level errors). The two-step estimator uses the cluster
#' covariance of the one-step moments. Generalised inverses are used when the
#' weighting matrix is singular.
#'
#' **Numerical agreement with other software.** Difference GMM reproduces
#' `plm::pgmm()` to numerical precision (coefficients, robust and Windmeijer
#' standard errors, Hansen statistic, serial-correlation tests) and the
#' published `xtabond2` results for the Arellano--Bond employment equation.
#' System GMM reproduces `plm::pgmm(transformation = "ld")` when
#' `iv_level = "level"`.
#'
#' @param data A long-format data frame with one row per unit and period.
#' @param outcome Name of the numeric outcome column.
#' @param unit,time Names of the unit and time identifier columns. `time`
#'   must be a regularly spaced numeric period index (for example the year);
#'   gaps are allowed and treated as missing periods.
#' @param covariates Optional character vector of time-varying regressor
#'   columns. They are treated as strictly exogenous unless listed in
#'   `predetermined` or `endogenous`. Lagged covariates can be created with
#'   [panel_lags()].
#' @param predetermined,endogenous Optional subsets of `covariates` to treat
#'   as predetermined (correlated with past errors only) or endogenous
#'   (correlated with past and current errors).
#' @param lags Number of lags \eqn{p} of the outcome in the model.
#' @param transformation `"difference"` for difference GMM or `"system"` for
#'   system GMM.
#' @param collapse If `TRUE`, collapse the GMM-type instruments.
#' @param step `"two"` (default) for the two-step estimator with
#'   Windmeijer-corrected standard errors, or `"one"` for the one-step
#'   estimator with cluster-robust standard errors.
#' @param maxlag Largest lag of the instrumenting variables used for the
#'   differenced equation (an integer of at least 2, or `Inf` for all
#'   available lags).
#' @param time_effects If `TRUE` (default), include period dummies.
#' @param iv_level How strictly exogenous covariates instrument the level
#'   equation of system GMM: `"diff"` (default) uses \eqn{\Delta x_{it}},
#'   which is valid when changes in the covariates are uncorrelated with the
#'   unit effects (the Blundell--Bond type assumption); `"level"` uses
#'   \eqn{x_{it}} itself, which additionally requires the covariates to be
#'   uncorrelated with the unit effects (the default of `plm::pgmm()` and of
#'   `iv()` in `xtabond2`); `"none"` uses the covariates in the differenced
#'   equation only. Ignored for difference GMM.
#' @param conf_level Confidence level for the reported intervals.
#' @return An object of class `c("dpd_gmm", "dpd_fit")` with elements
#'   `coefficients` and `vcov` (all parameters, including time dummies),
#'   `coef_table` (the tidy table of slope coefficients, class
#'   `gmm_coef_tbl`), `diagnostics` (one row, class `gmm_diag_tbl`) and
#'   `details` (instrument counts by block, one- and two-step results).
#'   `print()` shows the slope coefficients and the specification tests;
#'   `summary()` also lists the period dummies and the constant. `coef()`,
#'   `vcov()`, `nobs()` and `confint()` work as usual.
#' @references
#' Arellano, M. and Bond, S. (1991). Some tests of specification for panel
#' data: Monte Carlo evidence and an application to employment equations.
#' *Review of Economic Studies*, 58(2), 277--297. \doi{10.2307/2297968}
#'
#' Arellano, M. and Bover, O. (1995). Another look at the instrumental
#' variable estimation of error-components models. *Journal of Econometrics*,
#' 68(1), 29--51. \doi{10.1016/0304-4076(94)01642-D}
#'
#' Blundell, R. and Bond, S. (1998). Initial conditions and moment
#' restrictions in dynamic panel data models. *Journal of Econometrics*,
#' 87(1), 115--143. \doi{10.1016/S0304-4076(98)00009-8}
#'
#' Roodman, D. (2009). A note on the theme of too many instruments. *Oxford
#' Bulletin of Economics and Statistics*, 71(1), 135--158.
#' \doi{10.1111/j.1468-0084.2008.00542.x}
#'
#' Windmeijer, F. (2005). A finite sample correction for the variance of
#' linear efficient two-step GMM estimators. *Journal of Econometrics*,
#' 126(1), 25--51. \doi{10.1016/j.jeconom.2004.02.005}
#' @seealso [bcmm()], [gmm_compare()]
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' fit <- dpd_gmm(df, "y", "id", "t", covariates = "x",
#'                transformation = "system", collapse = TRUE)
#' fit
#' @export
dpd_gmm <- function(data, outcome, unit, time, covariates = NULL,
                    predetermined = NULL, endogenous = NULL, lags = 1L,
                    transformation = c("difference", "system"),
                    collapse = FALSE, step = c("two", "one"), maxlag = Inf,
                    time_effects = TRUE,
                    iv_level = c("diff", "level", "none"),
                    conf_level = 0.95) {
  transformation <- match.arg(transformation)
  step <- match.arg(step)
  iv_level <- match.arg(iv_level)
  .check_conf(conf_level)
  panel <- .dpd_panel(data, outcome, unit, time, covariates)
  des <- .dpd_design(panel, lags, time_effects, predetermined, endogenous)
  fit <- .fit_gmm(des, if (transformation == "difference") "d" else "ld",
                  isTRUE(collapse), step, maxlag, iv_level, conf_level)
  fit$call <- match.call()
  fit
}

#' Bias-corrected method of moments for dynamic panel models
#'
#' @description
#' Native R implementation of the fixed-effects bias-corrected
#' method-of-moments estimator of Breitung, Kripfganz and Hayakawa (2022) for
#' \deqn{y_{it} = \sum_{l=1}^{p} \alpha_l y_{i,t-l} + x_{it}'\beta + \delta_t +
#'   \mu_i + u_{it}}
#' with strictly exogenous covariates. The estimator corrects the first-order
#' condition of the within (fixed-effects) estimator for its Nickell bias, so
#' that the resulting moment conditions hold exactly for any fixed number of
#' periods. It uses no instruments and needs no assumption on the initial
#' observations.
#'
#' To our knowledge this is the first implementation of the estimator in R.
#' Until now it has been available through the authors' Stata command
#' `xtdpdbc`, whose published output `bcmm()` reproduces. Users of `xtdpdbc`
#' will find the corresponding options in the section on Stata below.
#'
#' @details
#' Let \eqn{e_{it}(\theta) = y_{it} - \sum_l \alpha_l y_{i,t-l} -
#' x_{it}'\beta} and let a tilde denote deviations from unit means over the
#' \eqn{T_i} observed periods of unit \eqn{i}. The moment functions are
#' \deqn{m_{\alpha_l, i}(\theta) = \sum_t y_{i,t-l}\,\tilde e_{it} +
#'   \frac{b_{i,l}(\alpha)}{T_i - 1} \sum_t \tilde e_{it}^2, \qquad
#'   m_{\beta, i}(\theta) = \sum_t x_{it}\,\tilde e_{it},}
#' where \eqn{b_{i,l}(\alpha) = T_i^{-1} \sum_{s,t:\, s - t \ge l}
#' \psi_{s-t-l}(\alpha)}, the sum runs over the observed periods of the unit,
#' and \eqn{\psi_j} are the impulse responses of the autoregressive
#' polynomial. For a balanced panel and \eqn{p = 1} this is
#' \eqn{b_T(\alpha) = T^{-1}\sum_{t=0}^{T-2}\sum_{s=0}^{t}\alpha^s} of the
#' paper. Expressing the correction through the observation pattern extends it
#' to unbalanced panels, including panels with gaps. Period dummies enter as
#' additional exogenous regressors.
#'
#' The equations \eqn{\sum_i m_i(\theta) = 0} are solved by Newton's method
#' with an analytical Jacobian, starting from the within estimator. Because
#' the correction is a polynomial in \eqn{\alpha}, the equations can have
#' several roots; a root is accepted only if the Jacobian is negative definite
#' (the second-order condition of the paper), and the search restarts from a
#' grid of starting values otherwise. The equations need not have a solution
#' in every sample either: with few units and periods, or very persistent
#' data, the corrected moment function may not cross zero. When no admissible
#' root is found the estimates are `NA` and the `note` column says why.
#'
#' Standard errors use the sandwich formula \eqn{D^{-1} S D^{-1\prime}}
#' with \eqn{D = \sum_i \nabla m_i} and \eqn{S = \sum_i m_i m_i'}, which is
#' robust to heteroskedasticity across units. The serial-correlation tests are
#' Arellano--Bond-type tests on the first-differenced residuals that account
#' for the estimation error through the influence function of the estimator.
#'
#' The estimator relies on serially uncorrelated errors with a constant
#' variance over time within each unit, and on strictly exogenous covariates.
#' It reproduces the output of the Stata command `xtdpdbc` (fixed-effects
#' version, `vce(robust)`) reported in Kripfganz and Breitung (2022) for the
#' Arellano--Bond data: coefficients and robust standard errors to the four
#' printed digits, for the first-order model and for the second-order model
#' with time effects on the unbalanced panel. This is an independent
#' implementation, not affiliated with or endorsed by the authors of the
#' estimator.
#'
#' @section Coming from Stata:
#' `bcmm()` covers the fixed-effects estimator of `xtdpdbc`:
#'
#' | `xtdpdbc` | `bcmm()` |
#' | --- | --- |
#' | `xtdpdbc y x1 x2, fe` | `bcmm(data, "y", unit, time, covariates = c("x1", "x2"), time_effects = FALSE)` |
#' | `lags(2)` | `lags = 2` |
#' | `teffects` | `time_effects = TRUE` |
#' | `vce(robust)` | the standard errors that are always reported |
#' | `from()` | `control = list(start = )` |
#' | `estat serial` | columns `ar1` and `ar2` of `$diagnostics` |
#'
#' Two differences are worth knowing. Period dummies are included by default
#' here (`time_effects = TRUE`), whereas `xtdpdbc` adds them only with
#' `teffects`. And the panel is declared through the `unit` and `time`
#' arguments instead of `xtset`; lagged covariates (`L.x` in Stata) are
#' created beforehand with [panel_lags()]. No constant is reported, because it
#' is absorbed by the unit effects.
#'
#' The serial-correlation tests follow this package's own derivation and have
#' not been compared with `estat serial`. The random-effects version (`re`),
#' the tests that come with it (`estat overid`, `estat hausman`) and
#' panel-corrected standard errors are not implemented.
#'
#' @inheritParams dpd_gmm
#' @param covariates Optional character vector of strictly exogenous
#'   time-varying regressor columns.
#' @param control Optional list of solver settings: `tol` (convergence
#'   tolerance, default `1e-10`), `maxit` (maximum Newton iterations per
#'   start, default `100`) and `start` (an optional starting vector for all
#'   coefficients, including time dummies).
#' @return An object of class `c("bcmm", "dpd_fit")`; see [dpd_gmm()] for the
#'   common elements. `details` additionally reports whether the solver
#'   converged to an admissible root (`valid_root`), whether the equations
#'   appear to have no solution (`no_solution`), the number of starting values
#'   tried and the within estimate (`fe`).
#' @references
#' Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected method
#' of moments estimators for dynamic panel data models. *Econometrics and
#' Statistics*, 24, 116--132. \doi{10.1016/j.ecosta.2021.07.001}
#'
#' Kripfganz, S. and Breitung, J. (2022). Bias-corrected estimation of linear
#' dynamic panel data models. *Proceedings of the 2022 London Stata
#' Conference*.
#' @seealso [dpd_gmm()] for difference and system GMM, and [gmm_compare()] to
#'   run them next to this estimator.
#' @concept xtdpdbc
#' @concept bias correction
#' @concept Nickell bias
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' fit <- bcmm(df, "y", "id", "t", covariates = "x")
#' fit
#'
#' # the within estimate it corrects (true value: 0.5)
#' c(within = fit$details$fe[["L1.y"]], corrected = coef(fit)[["L1.y"]])
#' @export
bcmm <- function(data, outcome, unit, time, covariates = NULL, lags = 1L,
                 time_effects = TRUE, conf_level = 0.95, control = list()) {
  .check_conf(conf_level)
  control <- .bcmm_control(control)
  panel <- .dpd_panel(data, outcome, unit, time, covariates)
  des <- .dpd_design(panel, lags, time_effects)
  fit <- .fit_bcmm(des, conf_level, control)
  fit$call <- match.call()
  fit
}

#' @keywords internal
#' @noRd
.bcmm_control <- function(control) {
  if (!is.list(control)) stop("`control` must be a list.", call. = FALSE)
  if (!length(control)) return(control)
  nms <- names(control) %||% rep("", length(control))
  if (any(!nzchar(nms)))
    stop("All elements of `control` must be named (`tol`, `maxit`, `start`).",
         call. = FALSE)
  bad <- setdiff(nms, c("tol", "maxit", "start"))
  if (length(bad))
    stop("Unknown `control` setting(s): ", paste(bad, collapse = ", "), ".",
         call. = FALSE)
  one <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v)
  if (!is.null(control$tol) && !(one(control$tol) && control$tol > 0))
    stop("`control$tol` must be a single positive number.", call. = FALSE)
  if (!is.null(control$maxit) &&
      !(one(control$maxit) && control$maxit >= 0 &&
          control$maxit == round(control$maxit)))
    stop("`control$maxit` must be a single non-negative integer.",
         call. = FALSE)
  control
}

# ---- methods ----------------------------------------------------------------

#' @export
coef.dpd_fit <- function(object, ...) object$coefficients

#' @export
vcov.dpd_fit <- function(object, ...) object$vcov

#' @importFrom stats nobs
#' @export
nobs.dpd_fit <- function(object, ...) object$diagnostics$n_obs

# `summary()` of a fit prints like the fit itself, but with every estimated
# parameter (period dummies and the constant included) instead of the slope
# coefficients only.
#' @export
summary.dpd_fit <- function(object, ...) {
  class(object) <- c("summary.dpd_fit", class(object))
  object
}

#' @export
print.summary.dpd_fit <- function(x, digits = 4, ...) {
  print.dpd_fit(x, digits = digits, full = TRUE, ...)
}

#' @export
print.dpd_fit <- function(x, digits = 4, full = FALSE, ...) {
  d <- x$diagnostics
  cat(x$estimator, "\n", sep = "")
  head <- sprintf("  outcome: %s | units: %d | observations: %d",
                  x$spec$outcome, d$n_units, d$n_obs)
  if (!is.na(d$n_instruments))
    head <- paste0(head, sprintf(" | instruments: %d", d$n_instruments))
  cat(head, "\n\n", sep = "")
  tab <- if (isTRUE(full))
    .coef_rows(x$method, x$coefficients, x$vcov, names(x$coefficients),
               x$conf_level)
  else x$coef_table
  tab <- as.data.frame(tab)[, c("term", "estimate", "std.error", "statistic",
                                "p.value", "conf.low", "conf.high")]
  print.data.frame(.fmt_doubles(tab, digits), row.names = FALSE)
  cat("\n")
  fmt <- function(v) formatC(v, format = "f", digits = 3)
  if (!is.na(d$hansen)) {
    cat(sprintf("Hansen J: chi2(%d) = %s, p = %s | Sargan: chi2(%d) = %s, p = %s\n",
                d$hansen_df, fmt(d$hansen), fmt(d$hansen_p),
                d$hansen_df, fmt(d$sargan), fmt(d$sargan_p)))
  }
  # Tests on the first-differenced residuals; only those that could be
  # computed are shown, and every line stays within 80 columns.
  ar <- c(if (!is.na(d$ar1))
            sprintf("AR(1) z = %s, p = %s", fmt(d$ar1), fmt(d$ar1_p)),
          if (!is.na(d$ar2))
            sprintf("AR(2) z = %s, p = %s", fmt(d$ar2), fmt(d$ar2_p)))
  if (length(ar))
    cat("Serial correlation: ", paste(ar, collapse = " | "), "\n", sep = "")
  if (inherits(x, "dpd_gmm")) {
    blocks <- x$details$instrument_blocks
    cat("Instrument columns:\n",
        paste0("  ", names(blocks), " [", as.integer(blocks), "]",
               collapse = "\n"),
        "\n", sep = "")
  }
  if (inherits(x, "bcmm") && isTRUE(x$details$valid_root) &&
      x$details$n_starts > 1L) {
    cat("Solver: admissible root found after ", x$details$n_starts,
        " starting values\n", sep = "")
  }
  if (!is.na(d$note)) cat("Note: ", d$note, "\n", sep = "")
  invisible(x)
}
