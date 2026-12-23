\name{lbmtest}
\alias{lbmtest}
\title{Leybourne-McCabe statistic for trend stationarity}
\description{Test an AR(p) null around a deterministic linear trend.}
\usage{
lbmtest(y, p = 1, matlab_compat = FALSE)
}
\arguments{
  \item{y}{A finite nonconstant univariate series with at least
  \code{2 * p + 5} regularly spaced observations.}
  \item{p}{A nonnegative integer AR order.}
  \item{matlab_compat}{Logical. Use the legacy normalization \eqn{N = T-1}
  instead of the default \eqn{N = T-p}.}
}
\details{
For positive p, the function fits ARMA(p,1) models with a mean to first
differences using multiple starting points. It selects the highest finite
log likelihood among converged fits with finite coefficients and finite
positive innovation variance. A failed search produces an error in both modes.

For detrended AR-filtered residuals \eqn{e}, the statistic equals
\code{sum(cumsum(e)^2) / (N * sum(e^2))}. The default finite-sample
convention counts retained observations. Both conventions agree when p is 1.
At p = 0 the default reduces to trend KPSS with bandwidth zero.

Under a pure random walk, cancelling AR and MA terms can impair identification
and reduce power. See Hobijn, Franses and Ooms (1998), Econometric Institute
Report 9802/A, Proposition 4.
}
\value{One numeric statistic. Large values reject. Use the trend critical
values from \code{\link{wtest_critical_values}(2)}.}
\examples{
y <- c(0, 2, 2, 1, 2, 1, -1, 2, 0, 0)
lbmtest(y, p = 0)
wtest(y, h = 2, lagtype = c(0, 0))
}
