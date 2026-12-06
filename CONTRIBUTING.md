# Contributing to gmmcompare

Thanks for taking the time to contribute!

## Filing issues

When filing a bug report, please include a minimal reproducible example
(a [reprex](https://reprex.tidyverse.org)) and the output of
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html). For feature
requests, describe the use case and, where it helps, the estimator/paper
you have in mind.

## Pull requests

- Discuss non-trivial changes in an issue first so we agree on the
  approach.

- Fork the repo and create a branch from `main`.

- Keep the package passing `R CMD check`:

  ``` r

  devtools::check()
  ```

- Style: the package ships an `.lintr` that follows the tidyverse style
  guide, relaxed where the numerical code departs from it on purpose
  (matrix notation such as `X` and `Z`, compact one-line statements).
  `lintr::lint_package()` should come back clean before you push.

- Documentation is generated with roxygen2 — edit the roxygen comments
  in `R/`, then run `devtools::document()`. Do not hand-edit files in
  `man/` or `NAMESPACE`.

- Add a test under `tests/testthat/` for any behaviour change, and a
  bullet to `NEWS.md`.

- Estimators are implemented natively and are checked against reference
  software in `tests/testthat/`
  ([`plm::pgmm()`](https://rdrr.io/pkg/plm/man/pgmm.html) for GMM,
  published `xtdpdbc` output for the bias-corrected method of moments).
  A change to an engine should keep those tests passing, or explain in
  the pull request why a reference value no longer applies.

## Code of Conduct

By participating you agree to abide by the [Code of
Conduct](https://takuma1102.github.io/gmmcompare/CODE_OF_CONDUCT.md).
