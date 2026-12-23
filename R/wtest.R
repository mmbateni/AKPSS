# Port of MATLAB code (c) Bart Hobijn 1997.
# Method: Hobijn, Franses and Ooms, "A Generalization of the KPSS-Test for
# Stationarity".

#' Generalized KPSS test
#'
#' @param y Numeric vector.
#' @param h Null hypothesis: 0 = zero mean, 1 = level, 2 = trend stationarity.
#' @param kerntype 0 = Bartlett, 1 = Quadratic Spectral.
#' @param lagtype c(0, m) for a fixed bandwidth m, or c(1, n) for automatic
#'   selection with pilot lag n.
#' @param matlab_compat Use the legacy pilot weights and, for h = 0,
#'   subtract the sample mean in the autocovariances only.
#' @return The test statistic. Large values reject stationarity.
wtest <- function(y, h = 1, kerntype = 0, lagtype = c(0, mb(4, length(y))),
                  matlab_compat = FALSE) {
  y <- .check_series(y)
  .check_number(h, "h", upper = 2, whole = TRUE)
  t <- length(y)
  e <- switch(as.character(h),
    "0" = y,
    "1" = stats::lm.fit(matrix(1, t, 1), y)$residuals,
    "2" = stats::lm.fit(cbind(1, seq_len(t)), y)$residuals,
    stop("`h` must be 0, 1 or 2."))
  e <- as.numeric(e)
  .check_residuals(e, y)
  # For h = 0, equations (4)-(6) use uncentered products for both
  # the bandwidth pilot and the long-run variance.
  sigma2 <- .long_run_variance(e, kerntype, lagtype, matlab_compat,
                              demean = h != 0 || matlab_compat)
  sum(cumsum(e)^2) / (t^2 * sigma2)
}

#' Asymptotic critical values for wtest() (and, with h = 2, lbmtest())
wtest_critical_values <- function(h = 1) {
  .check_number(h, "h", upper = 2, whole = TRUE)
  v <- switch(as.character(h),
    "0" = c(1.196, 1.656, 2.135, 2.787),
    "1" = c(0.347, 0.463, 0.574, 0.739),
    "2" = c(0.119, 0.146, 0.176, 0.216),
    stop("`h` must be 0, 1 or 2."))
  stats::setNames(v, c("10%", "5%", "2.5%", "1%"))
}
