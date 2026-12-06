# Plotting. ggplot2 is an Import; every plot returns a ggplot object that can
# be modified further.

# Estimator-family colours. The three hues are the first three slots of a
# categorical palette validated for colour-vision deficiencies on a white
# surface; reference estimators are drawn in neutral grey and externally added
# results in near-black, so no fourth hue is needed. Methods are always named
# on the axis as well, so colour never carries identity on its own.
.fam_cols <- c(
  "Reference"         = "#8c8c8c",
  "Difference GMM"    = "#257de0",
  "System GMM"        = "#f47230",
  "Bias-corrected MM" = "#00b894",
  "Other"             = "#191919"
)
.ink <- "#191919"
.ink2 <- "#666666"

#' @keywords internal
#' @noRd
.theme_gmm <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = .ink),
      axis.text = ggplot2::element_text(colour = .ink2),
      axis.title = ggplot2::element_text(colour = .ink2),
      strip.text = ggplot2::element_text(colour = .ink, face = "bold", hjust = 0),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#e7e7e7", linewidth = 0.3),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, colour = .ink2),
      plot.caption = ggplot2::element_text(colour = .ink2, hjust = 0,
                                           size = ggplot2::rel(0.8)),
      plot.caption.position = "plot",
      panel.spacing = ggplot2::unit(1.2, "lines")
    )
}

# Display label of a method (built-in label, or the method name itself for
# externally added results).
#' @keywords internal
#' @noRd
.label_of <- function(method) {
  lab <- unname(.method_labels[method])
  ifelse(is.na(lab), method, lab)
}

#' @keywords internal
#' @noRd
.fam_scales <- function(families) {
  present <- intersect(names(.fam_cols), unique(as.character(families)))
  list(
    ggplot2::scale_colour_manual(values = .fam_cols, limits = present),
    ggplot2::scale_fill_manual(values = .fam_cols, limits = present)
  )
}

# Forest plot of a coefficient table, one facet per term.
#' @keywords internal
#' @noRd
.forest <- function(df, band_terms = character(0), truth = NULL,
                    conf_level = 0.95, title = "Dynamic panel estimator comparison",
                    xlab = "Estimate") {
  df <- as.data.frame(df)
  df <- df[!is.na(df$estimate), , drop = FALSE]
  if (!nrow(df)) stop("No estimates to plot.", call. = FALSE)
  term_levels <- unique(df$term)
  df$term <- factor(df$term, levels = term_levels)
  df$label <- .label_of(df$method)
  df$label <- factor(df$label, levels = rev(unique(df$label)))
  df$family <- .method_family(df$method)

  caption <- sprintf("Points: estimates. Lines: %s%% confidence intervals.",
                     format(100 * conf_level))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$estimate, y = .data$label))

  # Range between the within and pooled OLS estimates of the lagged outcome
  # coefficient, which are biased in opposite directions.
  band <- do.call(rbind, lapply(intersect(band_terms, term_levels), function(tm) {
    fe <- df$estimate[df$method == "FE" & df$term == tm]
    ols <- df$estimate[df$method == "OLS" & df$term == tm]
    if (length(fe) != 1L || length(ols) != 1L) return(NULL)
    data.frame(term = factor(tm, levels = term_levels),
               xmin = min(fe, ols), xmax = max(fe, ols))
  }))
  if (!is.null(band)) {
    p <- p + ggplot2::geom_rect(
      data = band, inherit.aes = FALSE,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax),
      ymin = -Inf, ymax = Inf, fill = .fam_cols[["Reference"]], alpha = 0.14)
    caption <- paste(caption, "Shaded band: range between the within (FE)",
                     "and pooled OLS estimates.")
  }
  # Zero baseline, drawn only in panels whose estimates straddle zero (a
  # reference line would otherwise stretch the axis of every panel to zero).
  lo <- tapply(pmin(df$estimate, df$conf.low, na.rm = TRUE), df$term, min)
  hi <- tapply(pmax(df$estimate, df$conf.high, na.rm = TRUE), df$term, max)
  zero <- names(lo)[!is.na(lo) & lo < 0 & hi > 0]
  if (length(zero)) {
    p <- p + ggplot2::geom_vline(
      data = data.frame(term = factor(zero, levels = term_levels), value = 0),
      ggplot2::aes(xintercept = .data$value),
      colour = "#c2c2c2", linewidth = 0.4)
  }

  if (!is.null(truth)) {
    if (!is.numeric(truth) || is.null(names(truth)))
      stop("`truth` must be a named numeric vector (names are term names).",
           call. = FALSE)
    tv <- truth[names(truth) %in% term_levels]
    if (length(tv)) {
      p <- p + ggplot2::geom_vline(
        data = data.frame(term = factor(names(tv), levels = term_levels),
                          value = unname(tv)),
        ggplot2::aes(xintercept = .data$value),
        linetype = "dashed", colour = .ink, linewidth = 0.5)
      caption <- paste(caption, "Dashed line: true value.")
    }
  }

  has_ci <- is.finite(df$conf.low) & is.finite(df$conf.high)
  if (any(has_ci)) {
    p <- p + ggplot2::geom_linerange(
      data = df[has_ci, , drop = FALSE],
      ggplot2::aes(xmin = .data$conf.low, xmax = .data$conf.high,
                   colour = .data$family),
      linewidth = 0.8)
  }
  p +
    ggplot2::geom_point(ggplot2::aes(fill = .data$family), shape = 21,
                        colour = "white", stroke = 0.9, size = 3.2) +
    ggplot2::facet_wrap(ggplot2::vars(.data$term), scales = "free_x") +
    ggplot2::scale_y_discrete(limits = levels(df$label)) +
    .fam_scales(df$family) +
    ggplot2::labs(x = xlab, y = NULL, title = title,
                  caption = paste(strwrap(caption, 110), collapse = "\n")) +
    .theme_gmm() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(colour = .ink))
}

# Small multiples of the instrument count and the specification-test
# p-values, one row per estimator.
#' @keywords internal
#' @noRd
.diag_plot <- function(d, n_units) {
  d <- as.data.frame(d)
  has_any <- !(is.na(d$n_instruments) & is.na(d$hansen_p) &
                 is.na(d$ar1_p) & is.na(d$ar2_p))
  d <- d[has_any, , drop = FALSE]
  if (!nrow(d)) stop("No diagnostics to plot.", call. = FALSE)
  panels <- c("Instruments", "Hansen J: p-value", "AR(1): p-value",
              "AR(2): p-value")
  fp <- function(v) ifelse(v < 0.001, "<0.001", formatC(v, format = "f", digits = 3))
  long <- rbind(
    data.frame(method = d$method, panel = panels[1L], value = d$n_instruments,
               text = as.character(d$n_instruments)),
    data.frame(method = d$method, panel = panels[2L], value = d$hansen_p,
               text = fp(d$hansen_p)),
    data.frame(method = d$method, panel = panels[3L], value = d$ar1_p,
               text = fp(d$ar1_p)),
    data.frame(method = d$method, panel = panels[4L], value = d$ar2_p,
               text = fp(d$ar2_p))
  )
  labs_all <- .label_of(d$method)
  long$label <- factor(.label_of(long$method), levels = rev(unique(labs_all)))
  long$family <- .method_family(long$method)
  long <- long[!is.na(long$value), , drop = FALSE]
  long$panel <- factor(long$panel, levels = panels)

  # Per-panel axis ranges (via invisible points) and threshold lines. Value
  # labels start to the right of the mark, and to the right of the threshold
  # when the mark sits left of it, so that a label never covers the line.
  top_inst <- max(c(d$n_instruments, n_units), na.rm = TRUE)
  upper <- c(1.35 * top_inst, 1.35, 1.35, 1.35)
  thr <- c(n_units, 0.05, 0.05, 0.05)
  names(upper) <- names(thr) <- panels
  is_p <- long$panel != panels[1L]
  base <- ifelse(is_p, pmax(long$value, thr[as.character(long$panel)]),
                 long$value)
  long$text_x <- base + 0.05 * upper[as.character(long$panel)]
  lims <- data.frame(
    panel = factor(rep(panels, each = 2L), levels = panels),
    value = as.vector(rbind(0, upper)),
    label = long$label[1L])
  refs <- data.frame(panel = factor(panels, levels = panels), value = thr)
  lims <- lims[lims$panel %in% long$panel, , drop = FALSE]
  refs <- refs[refs$panel %in% long$panel, , drop = FALSE]

  caption <- paste(
    "Dashed lines: number of units (instrument panel) and p = 0.05 (test panels).",
    "First-order serial correlation is expected by construction; the AR(2) and",
    "Hansen tests should not reject. A Hansen p-value close to 1 is a sign of",
    "too many instruments.")
  ggplot2::ggplot(long, ggplot2::aes(x = .data$value, y = .data$label)) +
    ggplot2::geom_blank(data = lims) +
    ggplot2::geom_vline(data = refs, ggplot2::aes(xintercept = .data$value),
                        linetype = "dashed", colour = .ink2, linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$value,
                                       yend = .data$label,
                                       colour = .data$family),
                          linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$family), shape = 21,
                        colour = "white", stroke = 0.9, size = 3.2) +
    ggplot2::geom_text(ggplot2::aes(x = .data$text_x, label = .data$text),
                       hjust = 0, size = 3.3, colour = .ink) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), nrow = 1L,
                        scales = "free_x") +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0.04, 0.02)),
      breaks = function(l) {
        b <- pretty(c(0, l[2L]), n = 3L)
        b[b >= 0 & b <= l[2L]]
      }) +
    ggplot2::scale_y_discrete(limits = levels(long$label)) +
    .fam_scales(long$family) +
    ggplot2::labs(x = NULL, y = NULL, title = "Instrument counts and specification tests",
                  caption = paste(strwrap(caption, 110), collapse = "\n")) +
    .theme_gmm() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(colour = .ink))
}

#' Plot a comparison of dynamic panel estimators
#'
#' Draws the results of [gmm_compare()]. Three views are available:
#'
#' * `type = "coef"` (default): a forest plot with one panel per coefficient
#'   and one row per estimator, showing point estimates and confidence
#'   intervals. For a model with a single lag of the outcome, the range
#'   between the within and pooled OLS estimates -- which bracket a consistent
#'   estimate of the autoregressive coefficient -- is shaded.
#' * `type = "diagnostics"`: the instrument count of each estimator against
#'   the number of units, and the p-values of the Hansen test and of the
#'   tests for first- and second-order serial correlation.
#' * `type = "longrun"`: the persistence (sum of autoregressive coefficients)
#'   and the long-run effects of the covariates from [long_run()].
#'
#' @param object A `gmm_comparison` from [gmm_compare()] (or a
#'   `gmm_coef_tbl` for the coefficient method).
#' @param type Which view to draw; see above.
#' @param terms Optional character vector of terms to show (default: all).
#' @param methods Optional character vector of methods to show (default:
#'   all).
#' @param truth Optional named numeric vector of true coefficient values,
#'   drawn as dashed reference lines (for simulated data, e.g.
#'   `attr(sim_dpd(...), "truth")`).
#' @param band If `TRUE` (default), shade the range between the within and
#'   pooled OLS estimates when both are present.
#' @param conf_level Confidence level named in the caption of the
#'   coefficient-table method.
#' @param ... Unused.
#' @return A \pkg{ggplot2} object.
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")
#' autoplot(cmp, truth = attr(df, "truth"))
#' autoplot(cmp, type = "diagnostics")
#' autoplot(cmp, type = "longrun")
#' @importFrom ggplot2 autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.gmm_comparison <- function(object,
                                    type = c("coef", "diagnostics", "longrun"),
                                    terms = NULL, methods = NULL, truth = NULL,
                                    band = TRUE, ...) {
  type <- match.arg(type)
  pick <- function(df) {
    if (!is.null(methods)) df <- df[df$method %in% methods, , drop = FALSE]
    if (!is.null(terms) && "term" %in% names(df))
      df <- df[df$term %in% terms, , drop = FALSE]
    df
  }
  cl <- object$spec$conf_level
  if (type == "diagnostics") {
    return(.diag_plot(pick(as.data.frame(object$diagnostics)),
                      object$panel$n_units))
  }
  if (type == "longrun") {
    return(.forest(pick(as.data.frame(long_run(object))),
                   band_terms = if (band) "persistence" else character(0),
                   truth = truth, conf_level = cl,
                   title = "Persistence and long-run effects"))
  }
  band_terms <- if (band && object$spec$lags == 1L) object$spec$lag_terms
  else character(0)
  .forest(pick(as.data.frame(object$coef)), band_terms = band_terms,
          truth = truth, conf_level = cl)
}

#' @rdname autoplot.gmm_comparison
#' @exportS3Method ggplot2::autoplot
autoplot.gmm_coef_tbl <- function(object, truth = NULL, conf_level = 0.95, ...) {
  .forest(object, truth = truth, conf_level = conf_level)
}

#' @export
plot.gmm_comparison <- function(x, ...) print(autoplot(x, ...))

#' Plot the sensitivity of GMM estimates to the instrument lag depth
#'
#' One panel per GMM variant, tracing the coefficient and its confidence
#' interval as the maximum instrument lag (or the instrument count) grows.
#' The bias-corrected method-of-moments estimate is drawn as a horizontal
#' line and the range between the within and pooled OLS estimates is shaded.
#'
#' @param object A `gmm_lag_sensitivity` from [gmm_lag_sensitivity()].
#' @param x Horizontal axis: `"maxlag"` (the maximum instrument lag, default)
#'   or `"instruments"` (the resulting number of instruments).
#' @param band If `TRUE` (default), shade the range between the within and
#'   pooled OLS estimates.
#' @param ... Unused.
#' @return A \pkg{ggplot2} object.
#' @examples
#' df <- sim_dpd(N = 150, T = 7, rho = 0.5, beta = 1, seed = 1)
#' sens <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
#' autoplot(sens)
#' @exportS3Method ggplot2::autoplot
autoplot.gmm_lag_sensitivity <- function(object, x = c("maxlag", "instruments"),
                                         band = TRUE, ...) {
  x <- match.arg(x)
  df <- as.data.frame(object)
  ref <- attr(object, "reference")
  df$xv <- if (x == "maxlag") df$maxlag else df$n_instruments
  labs_all <- .label_of(unique(df$method))
  df$label <- factor(.label_of(df$method), levels = labs_all)
  df$family <- .method_family(df$method)
  df <- df[order(df$label, df$xv), , drop = FALSE]

  single <- df$label %in% names(which(table(df$label) == 1L))
  notes <- if (any(single)) "Ribbons and bars: confidence intervals."
  else "Ribbons: confidence intervals."
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$xv, y = .data$estimate))
  fams <- df$family
  if (!is.null(ref) && nrow(ref)) {
    fe <- ref$estimate[ref$method == "FE"]
    ols <- ref$estimate[ref$method == "OLS"]
    bc <- ref$estimate[ref$method == "BCMM"]
    if (band && length(fe) == 1L && length(ols) == 1L &&
        all(is.finite(c(fe, ols)))) {
      p <- p + ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
                                 ymin = min(fe, ols), ymax = max(fe, ols),
                                 fill = .fam_cols[["Reference"]], alpha = 0.14)
      notes <- paste(notes, "Shaded band: range between the within (FE)",
                     "and pooled OLS estimates.")
    }
    if (length(bc) == 1L && is.finite(bc)) {
      p <- p + ggplot2::geom_hline(
        data = data.frame(estimate = bc, family = "Bias-corrected MM"),
        ggplot2::aes(yintercept = .data$estimate, colour = .data$family),
        linewidth = 0.8)
      fams <- c(fams, "Bias-corrected MM")
    }
  }
  p <- p +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low,
                                      ymax = .data$conf.high,
                                      fill = .data$family),
                         alpha = 0.14, show.legend = FALSE) +
    ggplot2::geom_line(ggplot2::aes(colour = .data$family), linewidth = 0.8)
  if (any(single)) {
    p <- p + ggplot2::geom_linerange(
      data = df[single, , drop = FALSE],
      ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high,
                   colour = .data$family), linewidth = 0.8)
  }
  p +
    ggplot2::geom_point(ggplot2::aes(fill = .data$family), shape = 21,
                        colour = "white", stroke = 0.8, size = 2.8,
                        show.legend = FALSE) +
    ggplot2::facet_wrap(ggplot2::vars(.data$label)) +
    ggplot2::scale_x_continuous(breaks = function(l) {
      b <- unique(round(pretty(l)))
      b[b >= l[1L] & b <= l[2L]]
    }) +
    .fam_scales(fams) +
    ggplot2::labs(
      x = if (x == "maxlag") "Maximum instrument lag" else "Number of instruments",
      y = paste0("Estimate of ", df$term[1L]),
      title = "Sensitivity of GMM estimates to the instrument set",
      caption = paste(strwrap(notes, 110), collapse = "\n")) +
    .theme_gmm()
}

#' @export
plot.gmm_lag_sensitivity <- function(x, ...) print(autoplot(x, ...))
