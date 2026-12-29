# Shared exact conditional-permutation moments for single/multiradius KAMP.
# Rectangles use a streaming compiled pair scan with O(N*p) storage. The R
# fallback and Monte Carlo test reuse the same close-pair cache and formulas.
# No permutations, subsampling, or covariance approximation are used here.

.kamp_source_dir <- local({
  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile,
                  character(1))
  paths <- paths[nzchar(paths)]
  if (!length(paths)) stop("Load kamp_moments.R using source().")
  dirname(normalizePath(tail(paths, 1L), mustWork = TRUE))
})
.kamp_backend <- new.env(parent = baseenv())

initialize_kamp_backend <- function(
    cache_dir = getOption("kamp.cache_dir", file.path(tempdir(), "kamp_rcpp"))) {
  requested <- getOption("kamp.backend", "auto")
  if (!is.character(requested) || length(requested) != 1L || is.na(requested) ||
      !requested %in% c("auto", "cpp", "R")) {
    stop("kamp.backend must be auto, cpp, or R.")
  }
  if (requested == "R") return("R")
  if (exists("kind", envir = .kamp_backend, inherits = FALSE) &&
      !(requested == "cpp" && .kamp_backend$kind == "R")) {
    return(.kamp_backend$kind)
  }
  compiled <- tryCatch({
    if (!requireNamespace("Rcpp", quietly = TRUE)) stop("Rcpp is not installed.")
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    Rcpp::sourceCpp(file.path(.kamp_source_dir, "kamp_pair_sums.cpp"),
                    env = .kamp_backend, cacheDir = cache_dir,
                    rebuild = FALSE, showOutput = FALSE, verbose = FALSE)
    if (!exists("kamp_rect_pair_sums_cpp", envir = .kamp_backend, inherits = FALSE) ||
        !is.function(.kamp_backend$kamp_rect_pair_sums_cpp)) {
      stop("The compiled KAMP function was not loaded.")
    }
    TRUE
  }, error = function(e) {
    if (requested == "cpp") stop(e)
    message("Using R closepairs backend: ", conditionMessage(e))
    FALSE
  })
  .kamp_backend$kind <- if (compiled) "cpp" else "R"
  .kamp_backend$kind
}

.kamp_input <- function(ppp_obj, rvalue) {
  if (!requireNamespace("spatstat.geom", quietly = TRUE)) stop("spatstat.geom is required.")
  if (!inherits(ppp_obj, "ppp")) stop("ppp_obj must be a spatstat ppp object.")
  if (!is.numeric(rvalue) || !is.null(dim(rvalue)) || !length(rvalue) ||
      any(!is.finite(rvalue)) || any(rvalue <= 0) || any(diff(rvalue) <= 0)) {
    stop("rvalue must contain finite, positive, strictly increasing radii.")
  }
  n <- spatstat.geom::npoints(ppp_obj)
  marks <- spatstat.geom::marks(ppp_obj)
  if (is.null(marks) || !is.atomic(marks) || !is.null(dim(marks)) ||
      length(marks) != n || anyNA(marks) || any(!marks %in% c("background", "immune"))) {
    stop("ppp_obj must have background/immune marks with no missing values.")
  }
  immune <- marks == "immune"
  m <- sum(immune)
  if (n < 4L || m < 2L) stop("At least 4 total points and 2 immune points are required.")
  if (m == n) stop("All points are immune: permutation covariance is zero; the test is undefined.")
  window <- spatstat.geom::Window(ppp_obj)
  areaW <- spatstat.geom::area.owin(window)
  if (!is.finite(areaW) || areaW <= 0) stop("The observation window must have finite, positive area.")
  list(n = n, m = m, immune = immune, window = window, areaW = areaW,
       max_edge_weight = spatstat.geom::spatstat.options("maxedgewt"))
}

.kamp_pair_cache <- function(ppp_obj, rvalue, window, areaW, max_edge_weight) {
  rmax <- max(rvalue)
  # Expand only the search radius; the exact d <= rmax filter is retained.
  search_radius <- rmax + 4 * .Machine$double.eps * max(1, rmax)
  pairs <- spatstat.geom::closepairs(ppp_obj, search_radius, twice = FALSE, what = "ijd")
  inside <- pairs$d <= rmax
  pairs <- lapply(pairs, function(x) x[inside])
  bin <- findInterval(pairs$d, rvalue, left.open = TRUE) + 1L
  annulus <- lapply(seq_along(rvalue), function(s) which(bin == s))
  if (!length(pairs$i)) return(list(i = pairs$i, j = pairs$j, weight = numeric(), annulus = annulus))
  dx <- ppp_obj$x[pairs$j] - ppp_obj$x[pairs$i]
  dy <- ppp_obj$y[pairs$j] - ppp_obj$y[pairs$i]
  if (identical(window$type, "rectangle")) {
    weight <- pmin(areaW / ((diff(window$xrange) - abs(dx)) *
                            (diff(window$yrange) - abs(dy))), max_edge_weight)
  } else {
    if (!requireNamespace("spatstat.explore", quietly = TRUE)) {
      stop("Non-rectangular windows require spatstat.explore.")
    }
    weight <- spatstat.explore::edge.Trans(W = window, dx = dx, dy = dy,
                                          paired = TRUE, trim = max_edge_weight)
    reverse <- spatstat.explore::edge.Trans(W = window, dx = -dx, dy = -dy,
                                           paired = TRUE, trim = max_edge_weight)
    if (!isTRUE(all.equal(as.numeric(weight), as.numeric(reverse), tolerance = 1e-8))) {
      stop("The multivariate covariance requires symmetric edge-correction weights.")
    }
    weight <- (weight + reverse) / 2
  }
  if (any(!is.finite(weight)) || any(weight < 0)) stop("Invalid translation weight.")
  list(i = pairs$i, j = pairs$j, weight = weight, annulus = annulus)
}

.kamp_pair_sums_from_cache <- function(cache, n, immune) {
  p <- length(cache$annulus)
  row_sums <- matrix(0, n, p)
  R1_diag <- T_observed <- pair_counts <- numeric(p)
  marked_pair <- immune[cache$i] & immune[cache$j]
  running_rows <- numeric(n)
  running_squared <- running_observed <- running_count <- 0
  for (s in seq_len(p)) {
    index <- cache$annulus[[s]]
    if (length(index)) {
      sums <- rowsum(c(cache$weight[index], cache$weight[index]),
                     c(cache$i[index], cache$j[index]), reorder = FALSE)
      endpoints <- as.integer(rownames(sums))
      running_rows[endpoints] <- running_rows[endpoints] + sums[, 1L]
      running_squared <- running_squared + 2 * sum(cache$weight[index]^2)
      running_observed <- running_observed + 2 * sum(cache$weight[index][marked_pair[index]])
      running_count <- running_count + 2 * length(index)
    }
    row_sums[, s] <- running_rows
    R1_diag[s] <- running_squared
    T_observed[s] <- running_observed
    pair_counts[s] <- running_count
  }
  list(row_sums = row_sums, R1_diag = R1_diag,
       T_observed = T_observed, pair_counts = pair_counts)
}

.kamp_pair_sums_R <- function(ppp_obj, rvalue, immune, window, areaW, max_edge_weight) {
  cache <- .kamp_pair_cache(ppp_obj, rvalue, window, areaW, max_edge_weight)
  .kamp_pair_sums_from_cache(cache, spatstat.geom::npoints(ppp_obj), immune)
}

.kamp_moments_from_sums <- function(sums, rvalue, n, m, areaW) {
  p <- length(rvalue)
  npairs <- as.double(n) * (n - 1)
  mpairs <- as.double(m) * (m - 1)
  R0 <- colSums(sums$row_sums)
  radius_index <- outer(seq_len(p), seq_len(p), pmin)
  R1 <- matrix(sums$R1_diag[radius_index], p, p)
  # Centered formulas avoid subtracting two large second-moment estimates.
  M2 <- R1 - tcrossprod(R0) / npairs
  g <- sweep(sums$row_sums, 2L, R0 / n, "-")
  M3 <- crossprod(g)
  f2 <- mpairs / npairs
  coefficient2 <- 2 * f2 * ((n - m) / (n - 2)) * ((n - m - 1) / (n - 3))
  coefficient3 <- 4 * f2 * ((m - 2) / (n - 2)) * ((n - m) / (n - 3))
  Sigma <- (areaW / mpairs)^2 * (coefficient2 * M2 + coefficient3 * M3)
  Sigma <- (Sigma + t(Sigma)) / 2
  radius_names <- paste0("r=", format(rvalue, digits = 15, trim = TRUE))
  dimnames(Sigma) <- list(radius_names, radius_names)
  list(r = rvalue, khat = areaW * sums$T_observed / mpairs,
       expectation = areaW * R0 / npairs, var = unname(diag(Sigma)),
       covariance = Sigma, n = n, m = m, pair_counts = sums$pair_counts)
}

kamp_moments <- function(ppp_obj, rvalue) {
  input <- .kamp_input(ppp_obj, rvalue)
  if (identical(input$window$type, "rectangle") && initialize_kamp_backend() == "cpp") {
    sums <- .kamp_backend$kamp_rect_pair_sums_cpp(ppp_obj$x, ppp_obj$y, input$immune, rvalue,
                                                 diff(input$window$xrange), diff(input$window$yrange),
                                                 input$max_edge_weight)
  } else {
    sums <- .kamp_pair_sums_R(ppp_obj, rvalue, input$immune, input$window,
                              input$areaW, input$max_edge_weight)
  }
  .kamp_moments_from_sums(sums, rvalue, input$n, input$m, input$areaW)
}

.kamp_single_z <- function(moments, index = seq_along(moments$r)) {
  variance <- moments$var[index]
  if (any(!is.finite(variance)) || any(variance <= 0)) stop("Invalid KAMP variance.")
  unname((moments$khat[index] - moments$expectation[index]) / sqrt(variance))
}

.kamp_mahalanobis_setup <- function(moments) {
  if (!is.null(moments$pair_counts) && any(diff(c(0, moments$pair_counts)) == 0)) {
    stop("Permutation covariance is singular: each radius must add at least one pair.")
  }
  Sigma <- moments$covariance
  variance <- moments$var
  if (any(!is.finite(Sigma)) || any(variance <= 0)) {
    stop("Permutation covariance has zero/invalid variance; choose different radii.")
  }
  sd_K <- sqrt(variance)
  correlation <- Sigma / outer(sd_K, sd_K)
  eigenvalues <- eigen(correlation, symmetric = TRUE, only.values = TRUE)$values
  if (min(eigenvalues) <= 1e-10 * max(eigenvalues)) {
    stop("Permutation covariance is singular or numerically ill-conditioned; change radii.")
  }
  list(sd_K = sd_K, lower_chol = t(chol(correlation)))
}

.kamp_mahalanobis_X <- function(K, expectation, solver) {
  whitened <- forwardsolve(solver$lower_chol, (K - expectation) / solver$sd_K)
  X <- sum(whitened^2)
  if (!is.finite(X)) stop("The Mahalanobis statistic is not finite.")
  X
}

kamp_multi_result <- function(moments) {
  solver <- .kamp_mahalanobis_setup(moments)
  X <- .kamp_mahalanobis_X(moments$khat, moments$expectation, solver)
  p <- length(moments$r)
  list(r = moments$r, khat = moments$khat, expectation = moments$expectation,
       var = moments$var, covariance = moments$covariance, X = X, df = p,
       pvalue = stats::pchisq(X, df = p, lower.tail = FALSE), n = moments$n, m = moments$m)
}
