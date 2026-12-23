# Keep the MATLAB exponents. Hobijn, Franses and Ooms (1998), Table 6,
# prints 2/9 for mqs and 1/4 for nb. Table 3 gives the 2/9 Bartlett pilot rate.
.bandwidth <- function(x, t, exponent, factor = 1) {
  .check_number(x, "x")
  .check_number(t, "t", lower = 1, whole = TRUE)
  m <- trunc(factor * x * (t / 100)^exponent)
  if (!is.finite(m)) stop("The computed bandwidth is not finite.")
  m
}

#' Bartlett kernel, no automatic lag selection
mb <- function(x, t) .bandwidth(x, t, 1 / 4)

#' Quadratic Spectral kernel, no automatic lag selection
mqs <- function(x, t) .bandwidth(x, t, 1 / 4, 2 / 3)

#' `n` for lagsel() with the Bartlett kernel
nb <- function(x, t) .bandwidth(x, t, 2 / 9)

#' `n` for lagsel() with the Quadratic Spectral kernel
nqs <- function(x, t) .bandwidth(x, t, 2 / 25)
