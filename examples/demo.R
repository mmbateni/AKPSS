#Rscript examples/demo.R
for (f in list.files("R", full.names = TRUE)) source(f)

set.seed(1)
T <- 200
series <- list(stationary = as.numeric(arima.sim(list(ar = 0.5), T)),
               random_walk = cumsum(rnorm(T)))

for (name in names(series)) {
  y <- series[[name]]
  cat("\n==", name, "==\n")
  cat("KPSS, Bartlett, fixed bandwidth:", wtest(y, h = 1), "\n")
  cat("KPSS, QS, automatic bandwidth:  ", wtest(y, 1, 1, c(1, nqs(4, T))), "\n")
  cat("Choi, level:                    ", choitest(y, h = 1), "\n")
  cat("Leybourne-McCabe, p = 1:        ", lbmtest(y, p = 1), "\n")
}
cat("\nLevel critical values:\n"); print(wtest_critical_values(1))
cat("Trend critical values (also for Leybourne-McCabe):\n"); print(wtest_critical_values(2))
