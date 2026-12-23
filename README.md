# AKPSS

Cumulative sum tests for stationarity in base R. This package translates
MATLAB code by Bart Hobijn (1997) and uses the definitions in the
[1998 working paper by Hobijn, Franses and Ooms](https://www.feweb.vu.nl/econometriclinks/ooms/papers/ei9802.pdf).
The authors published [Generalizations of the KPSS-test for stationarity](https://doi.org/10.1111/j.1467-9574.2004.00272.x)
in 2004. References below use the working paper except where Choi (1994) is cited.

## Install locally

From the directory containing the extracted `AKPSS` folder, run
`R CMD INSTALL AKPSS` in a terminal. The package uses only base R and
the bundled `stats` package.

## Use

```r
library(AKPSS)
set.seed(1)
y <- as.numeric(arima.sim(list(ar = 0.5), 200))

stat <- wtest(y, h = 1)
stat > wtest_critical_values(1)[["5%"]]
wtest(y, h = 1, kerntype = 1, lagtype = c(1, nqs(4, length(y))))

lbmtest(y, p = 1)
wtest_critical_values(2)  # Trend critical values for the LBM statistic
omega <- choitest(y, h = 1)
choitest_pvalue(omega, h = 1)
omega > choitest_critical_values(h = 1)[["5%"]]
```

Supply a finite, regularly spaced numeric series without missing observations.
The functions use observation order and do not check time stamps.
For `wtest()`, choose `h = 0` for a known zero mean, `h = 1` for an
unknown level or `h = 2` for a linear trend. Large statistics reject the
specified null. A rejection can reflect a misspecified deterministic component.
Persistent stationary processes can produce substantial over-rejection.
Check sensitivity to the kernel and bandwidth.

## Statistical conventions and replication

| Calculation | Default | `matlab_compat = TRUE` |
|---|---|---|
| `wtest(h = 0)` | Uncentered products for the pilot and final variance, equations (4)-(6) | Center the series before both steps |
| Automatic pilot numerator | Lag orders 0 through n | Legacy indices 1 through n+1 |
| `choitest()` | Choi (1994), p. 726, deterministic lag | Earlier translation, including optional automatic selection |
| `lbmtest()` | Normalize by T-p | Normalize by T-1 |

The partial sums for `h = 0` always use the observed series. Standalone
`autocov(y)` still centers by default. Use `autocov(y, demean = FALSE)`
for raw lag products. Both variants divide by T.

**Choi stationarity tests.** Version 0.1.1 follows
[Choi (1994), pp. 725–731](https://doi.org/10.1017/S0266466600008744).
Choose `h = 1` for level stationarity or `h = 2` for trend stationarity.
Equations (8) and (9) regress cumulative observations on time or on time
and triangular numbers without an intercept. Both statistics on p. 726
have an outer square. This differs from the unsquared expression for
the trend case printed in the 1998 working paper.

With S[0] = 0, write d[t] = S[t] - S[t-1]. The short-run sum includes
d[1]^2. The long-run estimate uses uncentered products d[t] d[t+j] from
t = 2 through T-j, divided by T. Use symmetric weights k(j/ell) up to
lag ell, including for the quadratic spectral window. For Bartlett the
weight is 1 - j/ell. A zero truncation lag keeps only lag zero.
The resulting statistic simplifies to `(S[T]^2 / (2*T*long_run_variance) - 0.5)^2`.
Compatibility mode omits the first squared increment, centers the remaining
increments, divides lag products by T-1 and uses the earlier kernel weights.

Large statistics reject. Match `h` in the statistic, p-value and critical
values. Lemma 1 and Theorem 2 give the asymptotic null law
`(a * X - 1)^2 / 4`, with X chi-squared on one degree of freedom and
a = 1/5 (level) or 11/105 (trend). The helpers use this law directly.
Avoid rounding before comparison, especially near 0.25.
These are asymptotic probabilities. Finite-sample inference is sensitive to
lag selection. Use a deterministic sequence as in A.7, growing with T at a
rate O(T^delta) for some 0 < delta < 1/2. Automatic selection is available
only for replication (Choi, Section 4, and the 1998 paper, Proposition 3).

**Leybourne-McCabe statistic.** For p > 0, the package fits an ARMA(p,1)
with a mean to first differences using `stats::arima` and multiple starts.
Only converged fits with finite log likelihood, finite coefficients and
positive finite innovation variance enter selection. Both modes enforce
these checks. The fitted AR filter leaves T-p observations. The statistic is
`sum(cumsum(e)^2) / (N * sum(e^2))` for the detrended filtered residuals.
Choosing N = T-p is a finite-sample convention. The two conventions agree
for p = 1. With p = 0 the default equals trend KPSS at bandwidth zero.
For a pure random walk, AR and MA terms can cancel, causing weak identification
and loss of power (Proposition 4). Check sensitivity to p.

**Bandwidth sequences.** The functions retain the MATLAB exponents.
Table 6 prints 2/9 for `mqs` and 1/4 for `nb`. Table 3 gives the 2/9
Bartlett pilot rate. These choices are documented separately from the
correction to the pilot numerator.

| Function | Formula before truncation |
|---|---|
| `mb(x, t)` | x (t/100)^(1/4) |
| `mqs(x, t)` | (2/3) x (t/100)^(1/4) |
| `nb(x, t)` | x (t/100)^(2/9) |
| `nqs(x, t)` | x (t/100)^(2/25) |

## Numerical behavior

The tests rescale each series by its largest absolute observation before fitting.
Constant series and effectively exact regression fits raise errors. The relative
RMS cutoff for residuals is `sqrt(.Machine$double.eps)`. Very small fluctuations
relative to a large deterministic component can trigger this check. The pilot
uses the same tolerance relative to the sum of absolute contributions to its
denominator. The final long-run variance must exceed 64 machine epsilons
times the sum of absolute weighted contributions.

The default Choi calculation takes O(T (1 + min(ell, T))) time and O(T)
space. Computing every autocovariance in KPSS or compatibility mode takes
O(T^2) time and O(T) space. Filtering K fitted ARIMA candidates costs O(Kp) time and O(K)
additional list space, excluding the fit objects and optimization.

## Testing

From the package root run `Rscript tests/test-reference.R`,
`Rscript tests/test-regression.R` and `Rscript tests/test-choi.R`.
These commands load the local sources.
`R CMD check` exercises the installed package.

The 102 reference comparisons use GNU Octave values, with minimally
repaired Choi and LBM regression code. The LBM comparisons use supplied
AR coefficients. There is no MATLAB reference for the ARIMA optimization.
The second script checks all three KPSS hypotheses against direct lag
products, exercises the ML selection rules and tests invalid inputs,
scale changes and compatibility behavior.
The Choi tests compare the endpoint calculation with the full expression on
p. 726, check selected percentiles in Tables 1 and 2, and verify both branches
of the limiting distribution against standard normal probabilities.
