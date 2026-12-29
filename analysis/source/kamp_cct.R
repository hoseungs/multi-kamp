# Equal-weight Cauchy combination of the same two-sided single-radius p-values.
# T = mean(cot(pi * p)); the reference p-value is the standard Cauchy upper tail.
# Under dependence this reference is a tail approximation, not an exact null law.
# Reference: Liu and Xie (2020), https://doi.org/10.1080/01621459.2018.1554485
kamp_cct_pvalue <- function(pvalues) {
  if (!is.numeric(pvalues) || !is.null(dim(pvalues)) || !length(pvalues) ||
      any(!is.finite(pvalues)) || any(pvalues < 0 | pvalues > 1)) {
    stop("CCT pvalues must be a nonempty numeric vector of finite values in [0, 1].")
  }
  if (length(pvalues) == 1L) return(unname(pvalues))
  has_zero <- any(pvalues == 0)
  has_one <- any(pvalues == 1)
  # Opposing infinite terms have no unique limit; keep the combination unavailable.
  # Assessment scripts retain this NA as a non-rejection in the full denominator.
  if (has_zero && has_one) return(NA_real_)
  if (has_zero) return(0)
  if (has_one) return(1)
  if (all(pvalues == pvalues[1L])) return(unname(pvalues[1L]))

  # Reflect around 1/2 to preserve precision near either endpoint. Scale before
  # summing so even subnormal positive p-values do not overflow their cotangent.
  distance <- pmin(pvalues, 1 - pvalues)
  scale <- min(distance)
  transformed <- numeric(length(pvalues))
  small <- distance < 1e-8
  # cot(pi*p) = 1/(pi*p) to floating-point precision at this threshold.
  transformed[small] <- (scale / distance[small]) / pi
  interior <- !small & distance < .5
  transformed[interior] <- scale / tanpi(distance[interior])
  transformed[pvalues > .5] <- -transformed[pvalues > .5]
  scaled_statistic <- mean(transformed)
  statistic <- scaled_statistic / scale
  if (is.finite(statistic)) return(stats::pcauchy(statistic, lower.tail = FALSE))

  # Recover a representable tail even when the unscaled statistic overflows.
  tail <- atan(scale / abs(scaled_statistic)) / pi
  if (scaled_statistic > 0) tail else 1 - tail
}
