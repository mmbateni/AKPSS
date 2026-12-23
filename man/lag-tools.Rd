\name{lagsel}
\alias{lagsel}
\alias{autocov}
\alias{bartlett_kernel}
\alias{qs_kernel}
\alias{mb}
\alias{mqs}
\alias{nb}
\alias{nqs}
\title{Autocovariances, kernel weights and bandwidth selection}
\description{Compute lag products and weights for long-run variance estimation.}
\usage{
autocov(y, demean = TRUE)
bartlett_kernel(t, m)
qs_kernel(t, m)
mb(x, t)
mqs(x, t)
nb(x, t)
nqs(x, t)
lagsel(kerntype, acov, n, matlab_compat = FALSE)
}
\arguments{
  \item{y}{A nonempty finite univariate numeric series.}
  \item{demean}{Logical. Subtract the sample mean before forming products.}
  \item{t}{A positive integer sample size.}
  \item{m}{A finite nonnegative bandwidth. At zero only lag zero gets weight.}
  \item{x}{A finite nonnegative bandwidth multiplier.}
  \item{kerntype}{Use 0 for Bartlett or 1 for quadratic spectral weights.}
  \item{acov}{A finite vector of autocovariances at all lags from zero
  to one less than the sample size. Lag-zero variance must be positive.}
  \item{n}{An integer pilot lag between zero and \code{length(acov) - 1}.}
  \item{matlab_compat}{Logical. Use indices 1 through n+1 in the numerator
  instead of the lag orders 0 through n.}
}
\details{
The Bartlett weights use \code{max(1 - j / (m + 1), 0)} at each lag j,
including for fractional bandwidths. The quadratic spectral kernel uses
a series expansion near zero.

The deterministic bandwidths \code{mb} and \code{mqs} truncate
\eqn{x(t/100)^{1/4}} and \eqn{(2/3)x(t/100)^{1/4}}.
The pilot lags \code{nb} and \code{nqs} truncate
\eqn{x(t/100)^{2/9}} and \eqn{x(t/100)^{2/25}}.
Table 6 of Hobijn, Franses and Ooms (1998), Report 9802/A, prints
2/9 for \code{mqs} and 1/4 for \code{nb}. This package retains the MATLAB
sequences. Table 3 gives the 2/9 Bartlett pilot rate.

Automatic selection uses no prewhitening. A zero pilot lag gives zero
bandwidth. Otherwise a pilot sum within the square root of machine
epsilon times the sum of absolute contributions raises an error.
}
\value{
\code{autocov} returns the lag products summed at each lag and divided by
the full sample size. Each kernel returns a vector of length \code{t}
beginning at lag zero. The other functions return one bandwidth or pilot lag.
}
\examples{
y <- c(1, 2, -1, 4, 0, 2, 1)
g <- autocov(y, demean = FALSE)
lagsel(0, g, nb(4, length(y)))
qs_kernel(length(y), mqs(4, length(y)))
}
