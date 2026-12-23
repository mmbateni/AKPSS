\name{wtest}
\alias{wtest}
\alias{wtest_critical_values}
\title{Generalized KPSS statistic and asymptotic critical values}
\description{Test stationarity around zero, an unknown level or a linear trend.}
\usage{
wtest(y, h = 1, kerntype = 0, lagtype = c(0, mb(4, length(y))),
      matlab_compat = FALSE)

wtest_critical_values(h = 1)
}
\arguments{
  \item{y}{A nonconstant univariate numeric series with at least four finite,
  regularly spaced observations. No missing values are allowed.}
  \item{h}{Use 0 for zero mean, 1 for an unknown level or 2 for a linear trend.}
  \item{kerntype}{Use 0 for Bartlett or 1 for quadratic spectral weights.}
  \item{lagtype}{Use \code{c(0, m)} for a fixed bandwidth or \code{c(1, n)}
  for automatic selection with integer pilot lag \code{n}.}
  \item{matlab_compat}{Logical. Use legacy pilot weights and center the
  autocovariance inputs even when \code{h = 0}.}
}
\details{
With a known zero mean, the default takes raw products for both the pilot
and final variance. Partial sums always use the original series in this case.
The other two tests first regress on an intercept or an intercept and time.
Effectively zero residual variance or a nonpositive or numerically negligible
long-run variance produces an error. Persistent stationary processes can
lead to over-rejection in finite samples.
}
\value{
\code{wtest} returns one numeric statistic. Reject when it exceeds the
chosen upper-tail critical value. \code{wtest_critical_values} returns a
named numeric vector at 10, 5, 2.5 and 1 percent.
}
\references{Hobijn, B., Franses, P. H. and Ooms, M. (1998).
Generalizations of the KPSS-test for Stationarity. Econometric Institute
Report 9802/A, equations (4)-(6). Published version \doi{10.1111/j.1467-9574.2004.00272.x}.}
\seealso{\code{\link{lagsel}}, \code{\link{lbmtest}}}
\examples{
y <- c(0, 2, 2, 1, 2, 1, -1, 2, 0, 0)
wtest(y, h = 0)
wtest(y, h = 0, matlab_compat = TRUE)
wtest_critical_values(0)
}
