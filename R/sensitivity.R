# Sensitivity of the GMM estimates to the number of instruments.

#' Sensitivity of GMM estimates to the instrument lag depth
#'
#' Re-estimates difference and system GMM, with full and collapsed instrument
#' sets, for a range of maximum instrument lags, and collects one coefficient
#' together with the instrument count and the Hansen test at each depth. GMM
#' estimates that move with the number of instruments, or a Hansen p-value
#' that drifts towards one, are the classic symptoms of instrument
#' proliferation (Roodman 2009); the bias-corrected method of moments and the
#' within / pooled OLS estimates are attached as reference levels.
#'
#' @inheritParams gmm_compare
#' @param maxlags Integer vector of maximum instrument lags to try (each at
#'   least 2). Defaults to every depth from 2 to the number of periods minus
#'   one, thinned to at most ten values.
#' @param methods GMM variants to trace; any of `"DGMM"`, `"DGMM-c"`,
#'   `"SGMM"` and `"SGMM-c"`.
#' @param term The coefficient to trace. Defaults to the first lag of the
#'   outcome.
#' @return A data frame of class `gmm_lag_sensitivity` with columns `method`,
#'   `maxlag`, `term`, `estimate`, `std.error`, `conf.low`, `conf.high`,
#'   `n_instruments`, `hansen_p` and `ar2_p`. The attribute `"reference"`
#'   holds the pooled OLS, within and bias-corrected estimates of the same
#'   coefficient, and `"n_units"` the number of units.
#' @references
#' Roodman, D. (2009). A note on the theme of too many instruments. *Oxford
#' Bulletin of Economics and Statistics*, 71(1), 135--158.
#' \doi{10.1111/j.1468-0084.2008.00542.x}
#' @seealso [autoplot.gmm_lag_sensitivity()], [gmm_compare()]
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' sens <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
#' head(sens)
#' @export
gmm_lag_sensitivity <- function(data, outcome, unit, time, covariates = NULL,
                                predetermined = NULL, endogenous = NULL,
                                lags = 1L, maxlags = NULL,
                                methods = c("DGMM", "DGMM-c", "SGMM", "SGMM-c"),
                                term = NULL, time_effects = TRUE,
                                step = c("two", "one"),
                                iv_level = c("diff", "level", "none"),
                                conf_level = 0.95) {
  step <- match.arg(step)
  iv_level <- match.arg(iv_level)
  .check_conf(conf_level)
  gmm_set <- c("DGMM", "DGMM-c", "SGMM", "SGMM-c")
  methods <- unique(as.character(methods))
  bad <- setdiff(methods, gmm_set)
  if (length(bad))
    stop("`methods` must be GMM variants (", paste(gmm_set, collapse = ", "),
         "); got: ", paste(bad, collapse = ", "), ".", call. = FALSE)

  panel <- .dpd_panel(data, outcome, unit, time, covariates)
  des <- .dpd_design(panel, lags, time_effects, predetermined, endogenous)
  term <- term %||% des$lag_names[1L]
  if (length(term) != 1L || !term %in% des$slopes)
    stop("`term` must be one of: ", paste(des$slopes, collapse = ", "), ".",
         call. = FALSE)

  if (is.null(maxlags)) {
    maxlags <- 2:(panel$T - 1L)
    if (length(maxlags) > 10L)
      maxlags <- unique(round(seq(2, panel$T - 1L, length.out = 10L)))
  }
  if (!is.numeric(maxlags) || any(maxlags < 2) || any(maxlags != round(maxlags)))
    stop("`maxlags` must contain integers >= 2.", call. = FALSE)
  maxlags <- sort(unique(as.integer(maxlags)))

  rows <- list()
  for (meth in methods) {
    tr <- if (startsWith(meth, "D")) "d" else "ld"
    cl <- endsWith(meth, "-c")
    for (ml in maxlags) {
      fit <- tryCatch(.fit_gmm(des, tr, cl, step, ml, iv_level, conf_level),
                      error = function(e) NULL)
      if (is.null(fit)) next
      ct <- as.data.frame(fit$coef_table)
      ct <- ct[ct$term == term, , drop = FALSE]
      rows[[length(rows) + 1L]] <- data.frame(
        method = meth, maxlag = ml, term = term, estimate = ct$estimate,
        std.error = ct$std.error, conf.low = ct$conf.low,
        conf.high = ct$conf.high,
        n_instruments = fit$diagnostics$n_instruments,
        hansen_p = fit$diagnostics$hansen_p, ar2_p = fit$diagnostics$ar2_p,
        stringsAsFactors = FALSE)
    }
  }
  if (!length(rows))
    stop("None of the GMM specifications could be estimated.", call. = FALSE)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  ref <- lapply(c("OLS", "FE", "BCMM"), function(meth) {
    fit <- tryCatch(if (meth == "BCMM") .fit_bcmm(des, conf_level)
                    else .fit_ref(des, meth, conf_level),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    ct <- as.data.frame(fit$coef_table)
    ct[ct$term == term, , drop = FALSE]
  })
  ref <- do.call(rbind, Filter(Negate(is.null), ref))
  if (!is.null(ref)) rownames(ref) <- NULL

  attr(out, "reference") <- ref
  attr(out, "n_units") <- panel$N
  attr(out, "outcome") <- outcome
  class(out) <- c("gmm_lag_sensitivity", "data.frame")
  out
}

#' @export
print.gmm_lag_sensitivity <- function(x, digits = 3, ...) {
  df <- as.data.frame(x)
  cat("GMM lag-depth sensitivity for `", df$term[1L], "`\n", sep = "")
  ref <- attr(x, "reference")
  if (!is.null(ref) && nrow(ref)) {
    cat("  reference: ",
        paste0(ref$method, " = ", formatC(ref$estimate, format = "f", digits = digits),
               collapse = " | "), "\n", sep = "")
  }
  cat("\n")
  print.data.frame(.fmt_doubles(df[, setdiff(names(df), "term")], digits),
                   row.names = FALSE, ...)
  invisible(x)
}
