# Evaluate multiradius KAMP and every single-radius test from one geometry scan.
# Return order: p_multi, p_single_1, ..., p_single_length(rvalue), even for k=1.
# Single tests use two-sided Gaussian tails; Multi uses the unchanged omnibus chi-square tail.
.power_moment_path <- local({
  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile,
                  character(1))
  paths <- paths[nzchar(paths)]
  if (!length(paths)) stop("Load get_KAMP_power_pvalues.R using source().")
  file.path(dirname(dirname(normalizePath(tail(paths, 1L), mustWork = TRUE))),
            "type1error_assessment", "kamp_moments.R")
})
source(.power_moment_path, local = TRUE, encoding = "UTF-8")
source(file.path(dirname(dirname(.power_moment_path)), "kamp_cct.R"),
       local = TRUE, encoding = "UTF-8")
rm(.power_moment_path)

get_KAMP_power_pvalues <- function(ppp_obj, rvalue = c(.05, .10, .15, .20, .25)) {
  moments <- kamp_moments(ppp_obj, rvalue)
  multi <- kamp_multi_result(moments)
  z <- .kamp_single_z(moments)
  single <- 2 * stats::pnorm(-abs(z))
  names(single) <- paste0("p_single_", seq_along(rvalue))
  c(p_multi = unname(multi$pvalue), single)
}
