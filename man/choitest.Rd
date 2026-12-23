\name{choitest}
\alias{choitest}
\alias{choitest_pvalue}
\alias{choitest_critical_values}
\title{Choi (1994) tests for level and trend stationarity}
\description{Compute the residual-based statistic and its asymptotic
upper-tail probability or critical values.}
\usage{
choitest(y, h = 1, kerntype = 0, lagtype = c(0, mb(4, length(y))),
         matlab_compat = FALSE)

choitest_pvalue(statistic, h = 1)

choitest_critical_values(h = 1)
}
\arguments{
  \item{y}{A nonconstant univariate series of at least four finite,
  regularly spaced observations.}
  \item{h}{1 for level stationarity or 2 for trend stationarity.
  Use the same value for the statistic and inference.}
  \item{kerntype}{0 for Bartlett or 1 for quadratic spectral weights.}
  \item{lagtype}{Use \code{c(0, ell)} with a nonnegative integer truncation
  lag chosen independently of the observations. The default sequence
  increases with sample size. Zero keeps only lag zero.}
  \item{matlab_compat}{Logical. Reproduce the original translation, including
  support for \code{c(1, n)} with pilot lag between zero and
  \code{length(y) - 2}. Use this mode only for replication.}
  \item{statistic}{One finite nonnegative statistic from \code{choitest}.}
}
\details{
Equations (8) and (9) regress cumulative observations on time or on time
and triangular numbers, without a constant. Write the residuals as
\eqn{S_t}, with \eqn{S_0=0}, and their increments as \eqn{d_t}.
On page 726, the short-run variance includes all T squared increments.
The long-run variance uses uncentered lag products
\deqn{C(j)=T^{-1}\sum_{t=2}^{T-j} d_t d_{t+j},\quad j\ge 0.}
Use symmetry for negative lags. Weight the products by \eqn{k(j/\ell)}
through the smaller of \eqn{\ell} and \eqn{T-2}. For Bartlett weights,
the last weight at \eqn{j=\ell} is zero. Quadratic spectral weights are
also truncated here. The variance estimate must be strictly positive.
The zero-bandwidth option is a computational convention. For inference
under serial dependence, see assumptions A.7 and A.8 on page 726.

Telescoping the cross-products gives
\deqn{\omega_h=\left(\frac{S_T^2}{2T\widehat{\sigma}_{\ell}^2}
 -\frac{1}{2}\right)^2.}
The compatibility path instead omits the first squared increment, centers
the retained increments, divides lag products by T-1 and uses the legacy
kernel conventions. It permits automatic selection for replication.

Under the null, Lemma 1 and Theorem 2 give the limiting distribution
\eqn{(a_h X - 1)^2/4}, where \eqn{X} is chi-squared with one degree of
freedom, \eqn{a_1=1/5} and \eqn{a_2=11/105}. The upper tail includes
both preimages below 0.25. Critical values are computed by numerical
inversion. Avoid rounding near 0.25 and use Choi-specific critical values.
Finite-sample size and power depend on lag selection.
}
\value{\code{choitest} returns one statistic. Reject for large values.
\code{choitest_pvalue} returns its asymptotic upper-tail probability.
\code{choitest_critical_values} returns a named numeric vector at
10, 5, 2.5 and 1 percent upper-tail significance levels.}
\references{Choi, I. (1994). Residual-Based Tests for the Null of Stationarity
with Applications to U.S. Macroeconomic Time Series.
\emph{Econometric Theory}, 10, 720-746. \doi{10.1017/S0266466600008744}.}
\examples{
y <- c(4, 1, -1, 3, 4, 1, 2, 0)
w <- choitest(y, h = 1, lagtype = c(0, 2))
choitest_pvalue(w, h = 1)
choitest_critical_values(h = 1)
}
