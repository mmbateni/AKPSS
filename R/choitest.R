# Choi (1994), Econometric Theory 10, 720-746.
# Compatibility path based on MATLAB code (c) Bart Hobijn 1997.

# Page 726: for j >= 0 use T^-1 sum_{t=2}^{T-j} d[t] d[t+j].
# Negative lags are symmetric. Only d[2:T] enters the lag products.
.choi_lrv <- function(ds, kerntype, ell) {
  .check_number(ell, "ell", whole = TRUE)
  n <- length(ds)
  last <- min(ell, n - 1L)
  g <- as.numeric(stats::acf(ds, lag.max = last, type = "covariance",
                             demean = FALSE, plot = FALSE)$acf) * (n / (n + 1))
  # k(j/ell), with the zero-lag-only convention at ell = 0.
  # bartlett_kernel uses m+1 as its divisor, hence m = ell-1.
  weights <- if (kerntype == 0) {
    bartlett_kernel(last + 1L, max(0, ell - 1))
  } else {
    qs_kernel(last + 1L, ell)
  }
  terms <- g * weights
  terms[-1L] <- 2 * terms[-1L]
  sigma2 <- sum(terms)
  if (!is.finite(sigma2) || sigma2 <= 64 * .Machine$double.eps * sum(abs(terms)))
    stop("Choi long-run variance must be finite, positive and distinguishable from zero.")
  sigma2
}

#' Choi (1994) residual-based stationarity statistics
#'
#' @param h 1 = level (omega 1), 2 = trend (omega 2).
#' @param lagtype c(0, ell) with a nonnegative integer truncation lag.
#' @param matlab_compat Reproduce the earlier translation for comparison only.
#' @inheritParams wtest
choitest <- function(y, h = 1, kerntype = 0, lagtype = c(0, mb(4, length(y))),
                     matlab_compat = FALSE) {
  y <- .check_series(y)
  .check_number(h, "h", lower = 1, upper = 2, whole = TRUE)
  .check_kernel(kerntype)
  .check_flag(matlab_compat, "matlab_compat")
  .check_lagtype(lagtype)
  if (lagtype[1] == 1 && !matlab_compat)
    stop("choitest() requires a fixed bandwidth. ",
         "Automatic selection is available only for replication with matlab_compat = TRUE.")
  t <- length(y)
  cy <- cumsum(y)
  j <- seq_len(t)
  x <- if (h == 1) matrix(j, t, 1) else cbind(j, j * (j + 1) / 2)
  s <- as.numeric(stats::lm.fit(x, cy)$residuals)
  .check_residuals(s, cy)
  ds <- diff(s)

  if (matlab_compat) {
    sigma2 <- .long_run_variance(ds, kerntype, lagtype, matlab_compat)
    sigmax <- sum(ds^2) / t
    return((sum(s[-t] * ds) / (t * sigma2) - 0.5 * (1 - sigmax / sigma2))^2)
  }

  # With S[0] = 0, the short-run sum includes S[1]^2. The cross term
  # starts at 2. Telescoping avoids cancellation of the two variance terms.
  # 2 sum(S[t-1] d[t]) + sum(d[1:T]^2) = S[T]^2.
  sigma2 <- .choi_lrv(ds, kerntype, lagtype[2L])
  (0.5 * (s[t]^2 / (t * sigma2) - 1))^2
}

#' Asymptotic upper-tail probability for Choi's statistic
#' @param statistic Nonnegative scalar returned by choitest().
#' @param h 1 = level, 2 = trend.
choitest_pvalue <- function(statistic, h = 1) {
  .check_number(statistic, "statistic")
  .check_number(h, "h", lower = 1, upper = 2, whole = TRUE)
  # Lemma 1 and Theorem 2: omega = (a * chi-squared(1) - 1)^2 / 4.
  # Sum the two disjoint tails directly, including the branch at 1/4.
  a <- if (h == 1) 1 / 5 else 11 / 105
  r <- 2 * sqrt(statistic)
  stats::pchisq(max(0, 1 - r) / a, df = 1) +
    stats::pchisq((1 + r) / a, df = 1, lower.tail = FALSE)
}

#' Critical values from Choi (1994), Theorem 2, without table rounding
#' @param h 1 = level, 2 = trend.
choitest_critical_values <- function(h = 1) {
  .check_number(h, "h", lower = 1, upper = 2, whole = TRUE)
  alpha <- c("10%" = 0.10, "5%" = 0.05, "2.5%" = 0.025, "1%" = 0.01)
  vapply(alpha, function(p) {
    stats::uniroot(function(z) choitest_pvalue(z, h) - p,
                   interval = c(0, 0.25), tol = 1e-14)$root
  }, numeric(1))
}
