# The two blocks of 500 cohorts use the original image and survival seeds.
source("analysis/source/type1error_assessment/kamp_moments.R")
source("analysis/source/cox/fast_points.R")
Rcpp::sourceCpp("analysis/source/cox/cox_pair_sums.cpp")
stopifnot(requireNamespace("spatstat.explore", quietly = TRUE))
unit_window <- spatstat.geom::owin(c(0, 1), c(0, 1))

image_scores <- function(seed, group) {
  pp <- fast_points(seed, group)
  sums <- cox_pair_sums(pp$x, pp$y, pp$immune)
  m <- sum(pp$immune)
  moments <- .kamp_moments_from_sums(sums, radii, length(pp$x), m, 1)
  immune <- spatstat.geom::ppp(pp$x[pp$immune], pp$y[pp$immune], window = unit_window)
  # Same isotropic L and m(m-1) normalization as in the ovarian cancer study.
  L <- spatstat.explore::Lest(immune, r = c(0, radii), correction = "isotropic",
                              nlarge = 10000)$iso[-1L]
  c(m, moments$khat - moments$expectation, kamp_multi_result(moments)$X, L)
}

generate_cohort <- function(id) {
  b <- (id - 1L) %% 500L + 1L
  offset <- if (id <= 500L) 0 else 40000000
  group <- rep(c("null", "clust"), each = 50L)
  seeds <- 620000000 + offset + (b - 1) * 100 + seq_len(100)
  scores <- t(vapply(seq_len(100), function(i) image_scores(seeds[i], group[i]), numeric(12)))
  colnames(scores) <- c("m", d_names, "Q", l_names)

  # The two hazard settings share exponential draws and potential censoring times.
  set.seed(730000000 + offset + b)
  exp_draw <- rexp(100)
  censor <- ifelse(runif(100) < .20, runif(100, 0, 12), Inf)
  baseline <- log(2)/12
  t0 <- exp_draw / baseline
  t1 <- exp_draw / ifelse(group == "null", baseline/2.5, baseline)
  data.frame(id, image_seed = seeds, group, scores,
             time_null = pmin(t0, censor), event_null = as.integer(t0 <= censor),
             time_alternative = pmin(t1, censor), event_alternative = as.integer(t1 <= censor))
}
