# Exhaustive check of the analytical mean and covariance for a small image.
source("analysis/multi_kamp.R")
options(kamp.backend = "R")
x <- c(.07, .12, .25, .37, .44, .59, .68, .80)
y <- c(.10, .15, .25, .18, .23, .16, .30, .22)
r <- c(.10, .18, .26)
sets <- combn(seq_along(x), 3L)
image <- function(idx) {
  spatstat.geom::ppp(x, y, window = spatstat.geom::owin(), marks =
    factor(ifelse(seq_along(x) %in% idx, "immune", "background")))
}
fit <- kamp_moments(image(sets[,1]), r)
K <- t(apply(sets, 2, function(idx) {
  dx <- abs(outer(x[idx], x[idx], "-"))
  dy <- abs(outer(y[idx], y[idx], "-"))
  d <- sqrt(dx^2 + dy^2)
  vapply(r, function(h) sum((d > 0 & d <= h) / ((1 - dx)*(1 - dy)))/6, numeric(1))
}))
D <- sweep(K, 2, colMeans(K))
stopifnot(max(abs(colMeans(K) - fit$expectation)) < 1e-12,
          max(abs(crossprod(D)/nrow(K) - fit$covariance)) < 1e-12)
set.seed(1)
a <- multi_kamp(image(sets[,1]), r)
b <- multi_kamp(image(sets[,1]), r, B = 99L)
stopifnot(abs(a$Q - b$Q) < 1e-12, b$p_perm >= .01, b$p_perm <= 1)
message("Passed: conditional moments across 56 labelings and both calibrations of Q.")
