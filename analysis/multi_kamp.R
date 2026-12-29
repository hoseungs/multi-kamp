# Multi-KAMP for a marked spatstat point pattern. Run from the repository root.
source("analysis/source/get_permutation_distribution_mahalanobis_perm.R")

# Use marks "immune" and "background". B counts random labelings only.
multi_kamp <- function(pp, radii, B = 0L) {
  stopifnot(length(B) == 1L, is.numeric(B), is.finite(B), B >= 0,
            B == floor(B), B < .Machine$integer.max - 1)
  if (B > 0L) {
    fit <- get_permutation_distribution_mahalanobis_perm(pp, B + 1L, radii)
  } else {
    fit <- kamp_multi_result(kamp_moments(pp, radii))
  }
  list(Q = fit$X, df = length(radii), p_chisq = pchisq(fit$X, length(radii), lower.tail = FALSE),
       p_perm = if (B > 0L) fit$pvalue else NULL,
       radii = radii, D = unname(fit$khat - fit$expectation), Sigma = fit$covariance)
}
