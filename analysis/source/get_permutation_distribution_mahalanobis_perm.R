# Monte Carlo label-permutation test for the multiradius Mahalanobis statistic.
# Source this file to load the shared geometry and exact-moment helpers.
#
# ppp_obj: a spatstat ppp with background/immune marks.
# n: total comparisons INCLUDING the observed sample; n=1000 draws 999 labels.
# rvalue: finite, positive, strictly increasing radii.
# return_row_sums: include the pooled weighted degree at each cell and radius.
#
# Coordinates, window, and immune count remain fixed. Each permutation selects
# m positions uniformly without replacement. Independent draws can repeat a
# previous assignment, including the observed one; such draws are retained.
# Exact conditional mean/covariance are computed once, not estimated from MC.
# Observed and permuted statistics both use X = (K-mu)' Sigma^(-1) (K-mu).
# pvalue = (1 + sum(X_perm >= X_observed)) / n, with a roundoff tie tolerance.
# No chi-square approximation is used. n=1 consumes no RNG and returns p=1.
#
# Returns list(r, khat, expectation, var, covariance, X, X_perm, pvalue,
#              n, nperm, n_points, m, n_extreme, tie_tolerance).
# The input point pattern is unchanged. Set the random seed before calling.
# Close unordered pairs and capped translation weights are cached for all draws.
# Each unordered pair contributes twice to the ordered-pair K sum.
#
# Example:
# source("analysis/source/simulate_points.R")
# source("analysis/source/get_permutation_distribution_mahalanobis_perm.R")
# set.seed(123)
# pp <- simulate_points(2000, 0.2, type = "hom", immune = "null")
# result <- get_permutation_distribution_mahalanobis_perm(pp, n = 1000)
# result$pvalue

.kamp_helper_path <- local({
  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile,
                  character(1))
  paths <- paths[nzchar(paths)]
  if (!length(paths)) {
    paths <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  }
  file.path(dirname(normalizePath(tail(paths, 1L), mustWork = TRUE)),
            "type1error_assessment", "kamp_moments.R")
})
source(.kamp_helper_path, local = TRUE, encoding = "UTF-8")
rm(.kamp_helper_path)

get_permutation_distribution_mahalanobis_perm <- function(
    ppp_obj, n, rvalue = c(0.05, 0.10, 0.15, 0.20), return_row_sums = FALSE) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 1 || n != floor(n) || n > .Machine$integer.max) {
    stop("n must be one positive integer (including the observed sample).")
  }
  n <- as.integer(n)
  input <- .kamp_input(ppp_obj, rvalue)
  cache <- .kamp_pair_cache(ppp_obj, rvalue, input$window, input$areaW, input$max_edge_weight)
  sums <- .kamp_pair_sums_from_cache(cache, input$n, input$immune)
  moments <- .kamp_moments_from_sums(sums, rvalue, input$n, input$m, input$areaW)
  solver <- .kamp_mahalanobis_setup(moments)
  mpairs <- as.double(input$m) * (input$m - 1)
  calculate_K <- function(target) {
    selected_weights <- cache$weight * (target[cache$i] & target[cache$j])
    annular_T <- vapply(cache$annulus, function(index) 2 * sum(selected_weights[index]),
                        numeric(1))
    input$areaW * cumsum(annular_T) / mpairs
  }
  K <- calculate_K(input$immune)
  X <- .kamp_mahalanobis_X(K, moments$expectation, solver)
  X_perm <- numeric(n - 1L)
  for (b in seq_len(n - 1L)) {
    permuted_immune <- rep(FALSE, input$n)
    permuted_immune[sample.int(input$n, size = input$m, replace = FALSE)] <- TRUE
    X_perm[b] <- .kamp_mahalanobis_X(calculate_K(permuted_immune), moments$expectation, solver)
  }
  # Count differences within floating-point roundoff as ties.
  tie_tolerance <- 64 * .Machine$double.eps * max(1, abs(X))
  n_extreme <- sum(X_perm >= X - tie_tolerance)
  result <- list(r = rvalue, khat = K, expectation = moments$expectation, var = moments$var,
       covariance = moments$covariance, X = X, X_perm = X_perm,
       pvalue = (1 + n_extreme) / n,
       n = n, nperm = n - 1L, n_points = input$n, m = input$m,
       n_extreme = n_extreme, tie_tolerance = tie_tolerance)
  if (return_row_sums) result$row_sums <- sums$row_sums
  result
}
