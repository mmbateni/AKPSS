# Shared validation for the exported scalar arguments.
.check_number <- function(x, name, lower = 0, upper = Inf, whole = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.null(dim(x)) || !is.finite(x) ||
      x < lower || x > upper || (whole && x != trunc(x))) {
    stop("`", name, "` must be one finite ", if (whole) "integer" else "number",
         if (is.finite(upper)) paste0(" in [", lower, ", ", upper, "]")
         else paste0(" >= ", lower), ".", call. = FALSE)
  }
}

.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || !is.null(dim(x)) || is.na(x))
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
}

.check_kernel <- function(kerntype) {
  .check_number(kerntype, "kerntype", upper = 1, whole = TRUE)
}

.check_lagtype <- function(lagtype) {
  if (!is.numeric(lagtype) || !is.null(dim(lagtype)) || length(lagtype) != 2L ||
      any(!is.finite(lagtype)) || !lagtype[1] %in% 0:1 || lagtype[2] < 0 ||
      (lagtype[1] == 1 && lagtype[2] != trunc(lagtype[2])))
    stop("`lagtype` must be c(0, m) or c(1, n) with finite m >= 0 or integer n >= 0.")
}

.series_values <- function(y, minimum) {
  if (!is.numeric(y) || length(dim(y)) > 2L || NCOL(y) != 1L)
    stop("`y` must be a numeric vector (one series).")
  y <- as.numeric(y)
  if (length(y) < minimum || any(!is.finite(y)))
    stop("`y` needs at least ", minimum, " finite values and no NAs.")
  y
}

.check_series <- function(y) {
  y <- .series_values(y, 4L)
  if (all(y == y[1L])) stop("A constant series has no variation to test.")
  # Test statistics are dimensionless. Scale before squaring or fitting ARIMA
  # to avoid overflow, underflow and dependence on the units of y.
  y / max(abs(y))
}

.check_residuals <- function(e, response) {
  # Relative RMS threshold sqrt(machine epsilon), including exact fits.
  if (any(!is.finite(e)) ||
      mean(e^2) <= .Machine$double.eps * mean(response^2))
    stop("Residual variance is non-finite or effectively zero.")
}

# Long-run variance: gamma_0 + 2 * sum of kernel-weighted autocovariances.
.long_run_variance <- function(x, kerntype, lagtype, matlab_compat, demean = TRUE) {
  .check_kernel(kerntype)
  .check_lagtype(lagtype)
  .check_flag(matlab_compat, "matlab_compat")
  # Centered products can lose all variation, even for nonzero increments.
  if (demean) .check_residuals(x - mean(x), x)
  acov <- autocov(x, demean = demean)
  m <- if (lagtype[1] == 0) lagtype[2] else lagsel(kerntype, acov, lagtype[2], matlab_compat)
  kern <- if (kerntype == 0) bartlett_kernel(length(x), m) else qs_kernel(length(x), m)
  w <- c(1, rep(2, length(x) - 1))
  terms <- w * acov * kern
  sigma2 <- sum(terms)
  if (!is.finite(sigma2) || sigma2 <= 64 * .Machine$double.eps * sum(abs(terms)))
    stop("Long-run variance must be finite, positive and distinguishable from zero.")
  sigma2
}
