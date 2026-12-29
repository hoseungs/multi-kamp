# Section 3. Reproduce the Q-Q experiment in QQplot_assessment.R.
source("analysis/source/simulate_points.R")
source("analysis/source/get_permutation_distribution_mahalanobis_perm.R")
types <- c("hom", "inhomx2", "inhomholes")
radii <- c(.05, .10, .15, .20, .25)
B <- 1000L
j <- seq_len(B)
df <- length(radii)
reference <- data.frame(
  theoretical = qchisq((j - .5)/B, df),
  lower = qchisq(qbeta(.025, j, B + 1L - j), df),
  upper = qchisq(qbeta(.975, j, B + 1L - j), df)
)

# Retain the original thinning and seed order, omitting the eigenvalue plots.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
results <- lapply(seq_along(types), function(i) {
  set.seed(51138L + i - 1L)
  pool <- simulate_points(50000, .10, type = types[i], immune = "null")
  pp <- pool[runif(spatstat.geom::npoints(pool)) <= 2000/50000]
  perm <- get_permutation_distribution_mahalanobis_perm(pp, n = B + 1L, rvalue = radii)
  message(types[i], "  n = ", perm$n_points, "  m = ", perm$m)
  data.frame(type = types[i], reference, empirical = sort(perm$X_perm))
})
dir.create("output", showWarnings = FALSE)
write.csv(do.call(rbind, results), "output/qq_quantiles.csv", row.names = FALSE)
