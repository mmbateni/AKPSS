#' Automatic bandwidth selection (Newey and West, 1994), no prewhitening
#'
#' @param kerntype 0 = Bartlett, 1 = Quadratic Spectral.
#' @param acov Autocovariances from autocov().
#' @param n Number of lags used in the pilot estimate (integer).
#' @param matlab_compat TRUE reproduces the MATLAB weights (1:(n+1)) instead of
#'   the Newey-West lag orders (0:n).
lagsel <- function(kerntype, acov, n, matlab_compat = FALSE) {
  .check_kernel(kerntype)
  .check_flag(matlab_compat, "matlab_compat")
  if (!is.numeric(acov) || !is.null(dim(acov)) || !length(acov) ||
      any(!is.finite(acov)) || acov[1] <= 0)
    stop("`acov` must be a finite vector with positive lag-zero variance.")
  .check_number(n, "n", upper = length(acov) - 1, whole = TRUE)
  if (n == 0) return(0)

  t <- length(acov)
  g <- acov[1:(n + 1)]
  # The pilot is a ratio. Common scaling protects both sums at extreme units.
  g <- g / max(abs(g))
  lags <- if (matlab_compat) 1:(n + 1) else 0:n
  terms <- c(1, rep(2, n)) * g
  s0 <- sum(terms)
  if (!is.finite(s0) || abs(s0) <= sqrt(.Machine$double.eps) * sum(abs(terms)))
    stop("Pilot denominator s0 is non-finite or effectively zero.")

  if (kerntype == 0) {
    s1 <- sum(2 * lags * g)
    gam <- 1.1447 * ((s1 / s0)^2)^(1 / 3)
    min(t, trunc(gam * t^(1 / 3)))
  } else {
    s2 <- sum(2 * lags^2 * g)
    gam <- 1.3221 * ((s2 / s0)^2)^(1 / 5)
    min(t, gam * t^(1 / 5))
  }
}
