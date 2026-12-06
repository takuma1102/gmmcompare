#' gmmcompare: Compare GMM and bias-corrected estimators for dynamic panels
#'
#' `gmmcompare` runs the standard estimators for linear dynamic panel models
#' with unit effects on the **same** data and puts them on one tidy schema,
#' one regression table and one plot: difference GMM (Arellano and Bond 1991),
#' system GMM (Arellano and Bover 1995; Blundell and Bond 1998), their
#' collapsed-instrument variants (Roodman 2009), and the bias-corrected
#' method-of-moments estimator of Breitung, Kripfganz and Hayakawa (2022),
#' with pooled OLS and the within estimator as reference points. All
#' estimators are implemented natively.
#'
#' [bcmm()] is, to our knowledge, the first R implementation of the
#' bias-corrected method of moments, which has so far been available through
#' the Stata command `xtdpdbc`. It reproduces the published `xtdpdbc` output
#' and can be used on its own.
#'
#' Key functions:
#' \itemize{
#'   \item [gmm_compare()] -- run the estimators together.
#'   \item [gmm_table()], [autoplot.gmm_comparison()] -- side-by-side table
#'     and figures (coefficients, diagnostics, long-run effects).
#'   \item [bcmm()] -- the bias-corrected method of moments.
#'   \item [dpd_gmm()] -- difference and system GMM.
#'   \item [gmm_lag_sensitivity()] -- sensitivity to the instrument count.
#'   \item [as_gmm_coef()], [bind_gmm()] -- add results from other software.
#'   \item [sim_dpd()] -- simulate dynamic panels with known coefficients.
#' }
#'
#' The bias-corrected method-of-moments estimator is an independent
#' implementation and is not affiliated with or endorsed by the authors of
#' the method.
#'
#' @references
#' Arellano, M. and Bond, S. (1991). Some tests of specification for panel
#' data: Monte Carlo evidence and an application to employment equations.
#' *Review of Economic Studies*, 58(2), 277--297. \doi{10.2307/2297968}
#'
#' Blundell, R. and Bond, S. (1998). Initial conditions and moment
#' restrictions in dynamic panel data models. *Journal of Econometrics*,
#' 87(1), 115--143. \doi{10.1016/S0304-4076(98)00009-8}
#'
#' Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected method
#' of moments estimators for dynamic panel data models. *Econometrics and
#' Statistics*, 24, 116--132. \doi{10.1016/j.ecosta.2021.07.001}
#'
#' Roodman, D. (2009). A note on the theme of too many instruments. *Oxford
#' Bulletin of Economics and Statistics*, 71(1), 135--158.
#' \doi{10.1111/j.1468-0084.2008.00542.x}
#'
#' @keywords internal
#' @importFrom stats coef vcov
#' @importFrom ggplot2 autoplot .data
"_PACKAGE"

# Re-export the ggplot2 generic so autoplot() works without attaching ggplot2.
#' @export
ggplot2::autoplot
