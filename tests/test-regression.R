# Base R checks of the default formulas, compatibility options and failure paths.
source(if (dir.exists("tests")) "tests/helpers.Rinc" else "helpers.Rinc")

near <- function(x, expected, tolerance = 1e-10) {
  stopifnot(all(is.finite(x)), isTRUE(all.equal(
    as.numeric(x), as.numeric(expected), tolerance = tolerance
  )))
}

fails <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); NULL }, error = conditionMessage)
  if (is.null(msg) || !grepl(pattern, msg, ignore.case = TRUE))
    stop("Unexpected result for ", deparse(substitute(expr)), " (", msg, ")")
}

# At m = 2 the two known-mean statistics lie on opposite sides of 1.656.
y <- c(0, 2, 2, 1, 2, 1, -1, 2, 0, 0)
near(env$wtest(y, 0), 15 / 11)
near(env$wtest(y, 0, matlab_compat = TRUE), 250 / 43)
near(env$autocov(y, FALSE)[1], mean(y^2))
near(env$autocov(y)[1], mean((y - mean(y))^2))

# Direct lag products, explicit pilot weights and independent kernel formulas.
direct <- function(y, h, kernel, automatic) {
  t <- length(y)
  e <- switch(h + 1L, y, y - mean(y), resid(lm(y ~ seq_along(y))))
  g <- vapply(0:(t - 1), function(i) {
    sum(head(e, t - i) * tail(e, t - i)) / t
  }, numeric(1))
  m <- 4
  if (automatic) {
    j <- 1:4
    ratio <- 2 * sum(j^(kernel + 1) * g[j + 1]) / (g[1] + 2 * sum(g[j + 1]))
    m <- if (kernel == 0) floor(1.1447 * (t * ratio^2)^(1 / 3)) else
      1.3221 * (t * ratio^2)^(1 / 5)
    m <- min(t, m)
  }
  j <- seq_len(t - 1)
  z <- 6 * pi * j / (5 * m)
  weight <- if (m == 0) 0 else if (kernel == 0) {
    ifelse(j <= m, 1 - j / (m + 1), 0)
  } else {
    3 * (sin(z) - z * cos(z)) / z^3
  }
  sum(cumsum(e)^2) / (t^2 * (g[1] + 2 * sum(weight * g[-1])))
}

set.seed(19)
for (size in c(10, 37, 100, 250)) {
  for (i in 1:10) {
    x <- rnorm(size)
    for (h in 0:2) for (k in 0:1) for (auto in 0:1) {
      near(env$wtest(x, h, k, c(auto, 4)), direct(x, h, k, auto), 1e-8)
    }
  }
}

# Unit conversions, including ranges where unscaled squares would overflow
# or underflow, must leave well-conditioned test statistics unchanged.
for (scale in c(-1e-200, 1e200)) {
  for (h in 0:2) near(env$wtest(scale * y, h), env$wtest(y, h))
  near(env$choitest(scale * y, 2), env$choitest(y, 2))
  near(env$lbmtest(scale * y, 0), env$lbmtest(y, 0))
  g <- c(1, 0.25, -0.05, 0.01)
  near(env$lagsel(1, abs(scale) * g, 2), env$lagsel(1, g, 2))
  fails(env$lagsel(0, abs(scale) * c(1, -0.5 + 1e-12), 1), "s0")
  fails(env$wtest(scale * (1:10), 2), "residual")
}

# A failed fit can have the highest likelihood. No invalid candidate may win.
ok <- list(code = 0L, loglik = -14, coef = c(0.3, -0.5, 0), sigma2 = 1)
bad <- list(NULL, modifyList(ok, list(code = 1L, loglik = -10)),
            modifyList(ok, list(loglik = Inf)), modifyList(ok, list(coef = NA_real_)),
            modifyList(ok, list(sigma2 = 0)), modifyList(ok, list(sigma2 = NaN)))
winner <- modifyList(ok, list(loglik = -12))
stopifnot(identical(env$.lbm_best_fit(c(bad, list(ok, winner)), 1), winner))
fails(env$.lbm_best_fit(bad, 1), "converged")

# T-p and T-1 are identical for p=1. At p=0 the default is trend KPSS with m=0.
near(env$lbmtest(y, 0), env$wtest(y, 2, lagtype = c(0, 0)))
for (phi in list(numeric(0), 0.4, c(0.4, -0.1))) {
  near(env$.lbm_statistic(y, phi),
       env$.lbm_statistic(y, phi, TRUE) * (length(y) - 1) / (length(y) - length(phi)))
}
set.seed(31)
z <- tail(rnorm(661), 12)
legacy <- env$lbmtest(z, 3, matlab_compat = TRUE)
near(env$lbmtest(z, 3), legacy * 11 / 9)
# Check a finite fit without pinning a platform-dependent ML optimum.
stopifnot(is.finite(legacy), legacy > 0)

fails(env$wtest(rep(0, 10)), "constant")
fails(env$wtest(rep(1, 10), 0), "constant")
fails(env$wtest(1 + (1:10) * 1e-13, 0, matlab_compat = TRUE), "residual")
fails(env$wtest(1:10, 2), "residual")
fails(env$choitest(1:10, 2), "residual")
fails(env$choitest(c(3, rep(1, 9)), 1, matlab_compat = TRUE), "residual")
fails(env$lbmtest(1:10, 0), "residual")
fails(env$lbmtest(1:10, 1), "residual")
fails(env$lagsel(0, c(0, 0, 0), 1), "variance")
fails(env$lagsel(1, c(1, -0.5), 1), "s0")
fails(env$wtest(y, 1, lagtype = c(0, 1e30)), "long-run")
fails(env$choitest(y, lagtype = c(1, 2)), "fixed bandwidth")
stopifnot(is.finite(env$choitest(y, lagtype = c(1, 2), matlab_compat = TRUE)))
fails(env$autocov(c(1, NA)), "finite")
fails(env$autocov(y, 1), "demean")
fails(env$wtest(y, matlab_compat = NA), "matlab_compat")
fails(env$lbmtest(y, 1.2), "integer")
fails(env$wtest(y, h = "1"), "integer")
fails(env$wtest_critical_values(c(1, 2)), "integer")
fails(env$wtest(y, kerntype = TRUE), "kerntype")
fails(env$lagsel(1, c(1, 0), 2), "integer")
fails(env$lagsel(0, c(1, Inf), 1), "finite")
for (lt in list(c(0, NA), c(0, Inf), c(0, -1), c(1, 0.5), c(1, 2, 3)))
  fails(env$wtest(y, lagtype = lt), "lagtype")
for (kernel in list(env$bartlett_kernel, env$qs_kernel)) {
  fails(kernel(0, 2), "integer")
  fails(kernel(3, -1), "finite")
  fails(kernel(3, Inf), "finite")
  near(kernel(3, 0), c(1, 0, 0))
}
near(env$qs_kernel(5, 1e10), rep(1, 5))
for (bw in list(env$mb, env$mqs, env$nb, env$nqs)) {
  fails(bw(-1, 10), "finite")
  fails(bw(4, 0), "integer")
  fails(bw(c(4, 5), 10), "finite")
}
near(c(env$mb(12, 1000), env$mqs(12, 1000), env$nb(12, 1000), env$nqs(12, 1000)),
     c(21, 14, 20, 14))
cat("480 independent KPSS comparisons and regression checks passed.\n")
