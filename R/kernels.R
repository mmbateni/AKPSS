#' Bartlett kernel weights for lags 0 to t-1
bartlett_kernel <- function(t, m) {
  .check_number(t, "t", lower = 1, whole = TRUE)
  .check_number(m, "m")
  pmax(1 - (seq_len(t) - 1) / (m + 1), 0)
}

#' Quadratic Spectral kernel weights for lags 0 to t-1 (Andrews, 1991)
qs_kernel <- function(t, m) {
  .check_number(t, "t", lower = 1, whole = TRUE)
  .check_number(m, "m")
  if (m == 0) return(c(1, rep(0, t - 1)))
  z <- 1.2 * pi * (seq_len(t - 1) / m)
  # 3 * (sin(z) / z - cos(z)) / z^2 loses precision near zero.
  # If z overflows, the weight is already below double precision range.
  w <- numeric(length(z))
  small <- z < 0.01
  u <- z[small]^2
  w[small] <- 1 - u / 10 + u^2 / 280
  regular <- !small & is.finite(z)
  v <- z[regular]
  w[regular] <- (3 / v / v) * (sin(v) / v - cos(v))
  c(1, w)
}
