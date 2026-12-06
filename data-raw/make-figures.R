# Regenerate every image in man/figures/ from the CURRENT package.
#
# man/figures/ holds the images embedded in the README (and shown on the
# pkgdown home page). The vignette and the articles draw their own figures at
# build time, so only the README depends on this script. Change a plot or the
# API, rerun it, and the README updates immediately (it just links the files).
#
# Usage (from the package root):
#   devtools::load_all(".")          # or library(gmmcompare) on the installed pkg
#   source("data-raw/make-figures.R")
#
# This script is excluded from the build via .Rbuildignore (^data-raw$).

library(gmmcompare)
library(ggplot2)

fig_dir <- "man/figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
save_gg <- function(name, plot, width = 8, height = 4.2, dpi = 150) {
  ggsave(file.path(fig_dir, name), plot,
         width = width, height = height, dpi = dpi, bg = "white")
  message("wrote ", file.path(fig_dir, name))
}

## A simulated sample panel with known coefficients (rho = 0.6, beta = 1).
df <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, seed = 1)
cmp <- gmm_compare(df, "y", "id", "t", covariates = "x")

## 1. coefficient forest (compare_forest.png)
save_gg("compare_forest.png", autoplot(cmp, truth = attr(df, "truth")))

## 2. instrument counts and specification tests (diagnostics.png)
save_gg("diagnostics.png", autoplot(cmp, type = "diagnostics"),
        width = 9, height = 3.6)

## 3. persistence and long-run effects (long_run.png)
save_gg("long_run.png",
        autoplot(cmp, type = "longrun",
                 truth = c("persistence" = 0.6, "x (long-run)" = 2.5)))

## 4. sensitivity to the instrument lag depth (lag_sensitivity.png)
sens <- gmm_lag_sensitivity(df, "y", "id", "t", covariates = "x")
save_gg("lag_sensitivity.png", autoplot(sens), height = 4.8)

## 5. non-stationary initial conditions (initial_conditions.png)
df0 <- sim_dpd(N = 200, T = 7, rho = 0.6, beta = 1, burn = 0, seed = 1)
cmp0 <- gmm_compare(df0, "y", "id", "t", covariates = "x")
save_gg("initial_conditions.png", autoplot(cmp0, truth = attr(df0, "truth")))
