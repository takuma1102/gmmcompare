# Arellano-Bond (1991) UK employment data, as shipped with 'plm'.
abdata <- function() {
  e <- new.env()
  utils::data("EmplUK", package = "plm", envir = e)
  d <- e$EmplUK
  d$n <- log(d$emp); d$w <- log(d$wage)
  d$k <- log(d$capital); d$ys <- log(d$output)
  d
}

slopes <- function(fit, terms) unname(coef(fit)[terms])
ses <- function(fit, terms) unname(sqrt(diag(vcov(fit)))[terms])
