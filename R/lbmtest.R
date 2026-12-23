# Port of MATLAB code (c) Bart Hobijn 1997.

# Yule-Walker AR(p) coefficients of the detrended series
.lbm_yule_walker <- function(y, p) {
  if (p == 0) return(numeric(0))
  e <- as.numeric(stats::lm.fit(cbind(1, seq_along(y)), y)$residuals)
  .check_residuals(e, y)
  t <- length(e)
  gam <- vapply(0:p, function(k) sum(e[1:(t - k)] * e[(1 + k):t]) / t, numeric(1))
  # A singular initialization still leaves the zero-AR starts available.
  tryCatch(solve(stats::toeplitz(gam[1:p]), gam[2:(p + 1)]),
           error = function(e) NULL)
}

# An optimizer can return a finite likelihood even after hitting maxit.
.lbm_best_fit <- function(fits, p) {
  fits <- Filter(function(f) {
    !is.null(f) &&
      isTRUE(f$code == 0L) &&
      is.finite(f$loglik) &&
      all(is.finite(f$coef)) &&
      is.finite(f$sigma2) &&
      f$sigma2 > 0
  }, fits)
  if (!length(fits))
    stop("No valid converged ARIMA(", p, ",1,1) fit was obtained.")
  fits[[which.max(vapply(fits, function(f) f$loglik, numeric(1)))]]
}

# AR coefficients from an ARIMA(p,1,1) with drift, by maximum likelihood.
# Several starting values guard against local optima and optimiser failures.
.lbm_ar_coef <- function(y, p) {
  if (p == 0) return(numeric(0))
  dy <- diff(y)
  starts <- expand.grid(ar = c("yw", "zero"), ma = c(-0.9, -0.5, 0, 0.5),
                        stringsAsFactors = FALSE)
  yw <- .lbm_yule_walker(y, p)
  fits <- lapply(seq_len(nrow(starts)), function(i) {
    ar0 <- if (starts$ar[i] == "yw") yw else rep(0, p)
    if (is.null(ar0)) return(NULL)
    tryCatch(suppressWarnings(
      stats::arima(dy, order = c(p, 0, 1), include.mean = TRUE,
                   init = c(ar0, starts$ma[i], mean(dy)), method = "ML")),
      error = function(e) NULL)
  })
  best <- .lbm_best_fit(fits, p)
  as.numeric(best$coef[seq_len(p)])
}

# Statistic for given AR coefficients
.lbm_statistic <- function(y, phi, matlab_compat = FALSE) {
  t <- length(y)
  p <- length(phi)
  z <- y[(p + 1):t]
  for (i in seq_len(p)) z <- z - phi[i] * y[(p + 1 - i):(t - i)]
  x <- cbind(1, seq_len(t - p))
  e <- as.numeric(stats::lm.fit(x, z)$residuals)
  .check_residuals(e, z)
  n <- if (matlab_compat) t - 1 else t - p
  sum(cumsum(e)^2) / (n * sum(e^2))
}

#' Test of Leybourne and McCabe (1994, JBES)
#'
#' Null hypothesis: AR(p) process around a deterministic trend.
#' The default uses the T-p filtered observations for normalization.
#' This finite-sample convention coincides with the translation for p = 1.
#' AR and MA cancellation can impair identification under a pure random
#' walk (Hobijn et al., 1998, Proposition 4).
#'
#' @param y Numeric vector.
#' @param p AR order under the null (p >= 0).
#' @param matlab_compat Use legacy T-1 normalization. Both modes require
#'   converged fits with finite coefficients and positive innovation variance.
lbmtest <- function(y, p = 1, matlab_compat = FALSE) {
  y <- .check_series(y)
  .check_flag(matlab_compat, "matlab_compat")
  .check_number(p, "p", whole = TRUE)
  if (length(y) < 2 * p + 5)
    stop("`p` must be a non-negative integer, small relative to the sample size.")
  .lbm_statistic(y, .lbm_ar_coef(y, p), matlab_compat)
}
