# Evaluate single-radius and multiradius KAMP from one shared geometry scan.
# Returns c(p_single, p_multi) for one single_rvalue, or
# c(p_single_1, ..., p_single_k, p_multi) for multiple single radii.
# Single tests use two-sided Gaussian tails; Multi uses its chi-square omnibus tail.
# single_rvalue must be
# positive and strictly increasing, but need not be contained in rvalue.
# Load shared moment helpers relative to this source file.
.kamp_helper_path <- local({
  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile,
                  character(1))
  paths <- paths[nzchar(paths)]
  if (!length(paths)) {
    paths <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  }
  file.path(dirname(normalizePath(tail(paths, 1L), mustWork = TRUE)), "kamp_moments.R")
})
source(.kamp_helper_path, local = TRUE, encoding = "UTF-8")
source(file.path(dirname(dirname(.kamp_helper_path)), "kamp_cct.R"),
       local = TRUE, encoding = "UTF-8")
rm(.kamp_helper_path)

get_KAMP_pvalues <- function(ppp_obj, rvalue = c(.05, .10, .15, .20),
                              single_rvalue = .10) {
  if (!is.numeric(rvalue) || !is.null(dim(rvalue)) || !length(rvalue) ||
      any(!is.finite(rvalue)) || any(rvalue <= 0) || any(diff(rvalue) <= 0)) {
    stop("rvalue must contain finite, positive, strictly increasing radii.")
  }
  if (!is.numeric(single_rvalue) || !is.null(dim(single_rvalue)) || !length(single_rvalue) ||
      any(!is.finite(single_rvalue)) || any(single_rvalue <= 0) ||
      any(diff(single_rvalue) <= 0)) {
    stop("single_rvalue must contain finite, positive, strictly increasing radii.")
  }
  radii <- sort(unique(c(rvalue, single_rvalue)))
  moments <- kamp_moments(ppp_obj, radii)
  single <- match(single_rvalue, radii)
  p_single <- 2 * stats::pnorm(-abs(.kamp_single_z(moments, single)))
  multi <- match(rvalue, radii)
  selected <- moments
  selected$r <- rvalue
  selected$pair_counts <- moments$pair_counts[multi]
  for (name in c("khat", "expectation", "var")) selected[[name]] <- moments[[name]][multi]
  selected$covariance <- moments$covariance[multi, multi, drop = FALSE]
  p_multi <- kamp_multi_result(selected)$pvalue
  names(p_single) <- if (length(single_rvalue) == 1L) "p_single" else
    paste0("p_single_", seq_along(single_rvalue))
  c(p_single, p_multi = unname(p_multi))
}
