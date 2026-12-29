# Load the compiled backend with dyn.load("polygon_pairs.so") before calling.
polygon_pair_sums <- function(x, y, immune, rvalue, weights, x0, y0, xstep, ystep, grid) {
    n <- length(x)
    p <- length(rvalue)
    stopifnot(n > 1L, p > 0L, length(y) == n, length(immune) == n,
              is.matrix(weights), all(is.finite(weights)),
              isTRUE(all(immune %in% c(0,1))), all(is.finite(x)), all(is.finite(y)),
              all(is.finite(rvalue)), all(rvalue > 0), all(diff(rvalue) > 0),
              length(x0)==1L, length(y0)==1L, xstep > 0, ystep > 0)
    ng <- length(grid)
    stopifnot(ng >= 2L, grid[1L] == 0, all(diff(grid) > 0),
              grid[ng] == max(rvalue), all(is.finite(grid)))
    idx <- order(x)
    sums <- .C("mk_survival_pairs",
               as.double(x[idx]), as.double(y[idx]), as.integer(immune[idx]), as.integer(n),
               as.double(rvalue), as.integer(p), as.double(weights), as.integer(dim(weights)),
               as.double(c(x0, y0, xstep, ystep)),
               rows=double(n*p), squared=double(p), observed=double(p), counts=double(p),
               as.double(grid), as.integer(ng), all_grid=double(ng), target_grid=double(ng))
    list(row_sums=matrix(sums$rows, n, p)[order(idx), , drop=FALSE],
         R1_diag=sums$squared, T_observed=sums$observed, pair_counts=sums$counts,
         all_grid=cumsum(sums$all_grid), target_grid=cumsum(sums$target_grid))
}
