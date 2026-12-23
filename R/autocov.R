#' Autocovariances of orders 0 to T-1, divided by T
#'
#' @param y One finite numeric series.
#' @param demean Subtract the sample mean. Use FALSE for a known zero mean.
autocov <- function(y, demean = TRUE) {
  y <- .series_values(y, 1L)
  .check_flag(demean, "demean")
  g <- as.numeric(stats::acf(y, lag.max = length(y) - 1,
                            type = "covariance", demean = demean, plot = FALSE)$acf)
  if (any(!is.finite(g))) stop("Non-finite autocovariance. Rescale `y`.")
  g
}
