# A single image, five radii, and two ways to calibrate the same statistic.
source("analysis/multi_kamp.R")
source("analysis/source/simulate_points.R")
set.seed(123)
pp <- simulate_points(1000, .10, type = "hom", immune = "mixed", sd = .05,
                      k = 20L, kappa = .90, eta = .95)
fit <- multi_kamp(pp, c(.05, .10, .15, .20, .25), B = 999)
print(unlist(fit[c("Q", "df", "p_chisq", "p_perm")]))
print(data.frame(radius = fit$radii, deviation = fit$D))
