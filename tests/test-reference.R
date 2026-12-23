source(if (dir.exists("tests")) "tests/helpers.Rinc" else "helpers.Rinc")

d <- read.csv(file.path(ref_dir, "series.csv"), header = FALSE, col.names = c("ar", "rw"))
ref <- read.csv(file.path(ref_dir, "values.csv"))
phi <- c(0.4, -0.1)

got <- vapply(seq_len(nrow(ref)), function(i) {
  r <- ref[i, ]; y <- d[[r$series]]; lt <- c(r$auto, r$n)
  switch(r$fun,
    wtest = env$wtest(y, r$h, r$kern, lt, matlab_compat = TRUE),
    choitest = env$choitest(y, r$h, r$kern, lt, matlab_compat = TRUE),
    lbm = env$.lbm_statistic(y, phi[seq_len(r$n)], matlab_compat = TRUE),
    env[[r$fun]](r$n, length(y)))
}, numeric(1))

rel <- abs(got - ref$value) / pmax(abs(ref$value), 1e-8)
cat(nrow(ref), "comparisons, largest relative difference:", max(rel), "\n")
stopifnot(all(is.finite(got)), max(rel) < 1e-6)
