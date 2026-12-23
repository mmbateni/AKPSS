source(if (dir.exists("tests")) "tests/helpers.Rinc" else "helpers.Rinc")

# Direct version of p. 726. Fit on a polynomial basis, recover all increments
# from fitted coefficients, and form lag products without acf or package kernels.
direct_choi <- function(y, h, k, ell) {
  n <- length(y)
  j <- seq_len(n)
  design <- if (h == 1) matrix(j, n, 1) else cbind(j, j^2)
  b <- qr.solve(design, cumsum(y))
  d <- y - b[1]
  if (h == 2) d <- d - b[2] * (2 * j - 1)
  s <- cumsum(d)
  short <- sum(d^2) / n
  long <- sum(d[-1]^2) / n
  for (i in seq_len(min(ell, n - 2))) {
    z <- 6 * pi * i / (5 * ell)
    weight <- if (k == 0) 1 - i / ell else 3 * (sin(z) - z * cos(z)) / z^3
    a <- 2:(n - i)
    long <- long + 2 * weight * sum(d[a] * d[a + i]) / n
  }
  cross <- sum(s[-n] * d[-1]) / n
  (cross / long - (1 - short / long) / 2)^2
}

set.seed(1994)
errors <- numeric()
for (n in c(8, 31, 100)) for (i in seq_len(10)) {
  y <- rnorm(n)
  for (h in 1:2) for (k in 0:1) for (ell in c(0, 1, 3, 5)) {
    val <- env$choitest(y, h, k, c(0, ell))
    ref <- direct_choi(y, h, k, ell)
    errors <- c(errors, abs(val - ref) / max(1, abs(ref)))
  }
}
stopifnot(length(errors) == 480L, max(errors) < 1e-10)
cat(length(errors), "Choi comparisons, maximum scaled error", max(errors), "\n")

# S = (3, -3, 1, 0, 0) is orthogonal to both regression designs.
# S[1] is nonzero, so excluding the first squared increment changes the result.
y <- c(3, -6, 4, -1, 0)
for (h in 1:2) {
  stopifnot(abs(env$choitest(y, h, lagtype = c(0, 0)) - 0.25) < 1e-14,
            abs(env$choitest(y, h, 0, c(0, 0), TRUE) - 0.325967871096) < 1e-11)
  # For a zero bandwidth the raw product denominator is 53 / 5.
  stopifnot(abs(env$.choi_lrv(diff(cumsum(y)), 0, 0) - 53 / 5) < 1e-13)
  cv <- env$choitest_critical_values(h)
  tabulated <- if (h == 1) c(0.2485, 0.2496, 0.2500) else c(0.2492, 0.2498, 0.2500)
  stopifnot(identical(names(cv), c("10%", "5%", "2.5%", "1%")),
            all(diff(cv) > 0), all(cv < 0.25),
            all(round(cv[c(1, 2, 4)], 4) == tabulated))
  p <- vapply(cv, env$choitest_pvalue, numeric(1), h = h)
  stopifnot(max(abs(p - c(.10, .05, .025, .01))) < 1e-10)

  # Independently check both branches of Theorem 2 with a standard normal.
  a <- if (h == 1) 1/5 else 11/105
  for (z in c(0, .01, .2, .24999, .25, .25001, .9)) {
    lo <- sqrt(max(0, 1 - 2 * sqrt(z)) / a)
    hi <- sqrt((1 + 2 * sqrt(z)) / a)
    tail <- 2 * (pnorm(lo) - 0.5 + pnorm(-hi))
    stopifnot(abs(env$choitest_pvalue(z, h) - tail) < 1e-13)
  }
}
stopifnot(inherits(try(env$choitest(y, lagtype = c(0, 1.2)), silent = TRUE), "try-error"),
          inherits(try(env$choitest_pvalue(-1), silent = TRUE), "try-error"),
          inherits(try(env$choitest_critical_values(0), silent = TRUE), "try-error"))
