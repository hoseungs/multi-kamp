# Simulate background/immune marks on [0, 1]^2.
# Background types: hom, inhomx2, inhomholes.
# Immune modes: null, clust, inhib, mixed.
# Set the random seed before calling simulate_points().

# Evaluate the existing scSpatialSIM Gaussian field with one solve per kernel.
# rho is a covariance; the exponent is -d' Sigma^-1 d, without a factor of 1/2.
.simulate_kernel_grid <- function(grid, gauss_tab, cores = 1L) {
  probability <- numeric(nrow(grid))
  if (!length(probability)) return(probability)
  for (j in seq_len(nrow(gauss_tab))) {
    dx <- grid[[1L]] - gauss_tab$x[j]
    dy <- grid[[2L]] - gauss_tab$y[j]
    sigma <- matrix(c(gauss_tab$sd.x[j]^2, rep(gauss_tab$rho[j], 2L),
                      gauss_tab$sd.y[j]^2), nrow = 2L)
    inverse <- solve(sigma)
    distance2 <- (dx * inverse[1L, 1L] + dy * inverse[2L, 1L]) * dx +
      (dx * inverse[1L, 2L] + dy * inverse[2L, 2L]) * dy
    probability <- pmax(probability, exp(-distance2))
  }
  probability
}

# Fixed hole count; widths are supplied in scSpatialSIM's internal coordinates.
# Other package arguments (including hole_prob) do not control this sampler.
.simulate_hole_kernels <- function(xmin, xmax, ymin, ymax, sdmin, sdmax, ...) {
  k <- 5L
  kernels <- data.frame(x = stats::runif(k, xmin, xmax),
                        y = stats::runif(k, ymin, ymax),
                        sd.x = stats::runif(k, sdmin, sdmax),
                        sd.y = stats::runif(k, sdmin, sdmax))
  bound <- kernels$sd.x * kernels$sd.y
  kernels$rho <- stats::runif(k, -bound, bound)
  kernels
}

# Use local function copies; never modify the installed package namespace.
# Keep probability scaling and assignments; override only hole kernel sampling.
.simulate_grid_generator <- function(name) {
  generator <- NULL
  function(...) {
    if (is.null(generator)) {
      copy <- getExportedValue("scSpatialSIM", name)
      scope <- new.env(parent = environment(copy))
      scope$CalculateGrid <- .simulate_kernel_grid
      if (name == "GenerateHoles") scope$generate_holes <- .simulate_hole_kernels
      environment(copy) <- scope
      generator <<- copy
    }
    generator(...)
  }
}
.simulate_generate_holes <- .simulate_grid_generator("GenerateHoles")
.simulate_generate_cell_positivity <- .simulate_grid_generator("GenerateCellPositivity")

# Preserve immune-label generation and the order of thinning and hole removal.
.simulate_base_points <- function(lambda_n, abundance, type, clustered, sd, k) {
  wm <- spatstat.geom::owin(c(0, 1), c(0, 1))
  mark_levels <- c("background", "immune")
  make_pattern <- function(x, y, is_immune) {
    spatstat.geom::ppp(x, y, window = wm,
      marks = factor(ifelse(is_immune, "immune", "background"), levels = mark_levels))
  }
  empty_pattern <- function() make_pattern(numeric(0), numeric(0), logical(0))
  if (lambda_n == 0) return(empty_pattern())

  # Independent marked PPPs: the x^2 intensity integrates to lambda_n.
  if (!clustered && type != "inhomholes") {
    intensities <- lambda_n * c(1 - abundance, abundance)
    if (type == "inhomx2") {
      intensities <- list(
        function(x, y) 3 * lambda_n * (1 - abundance) * x^2,
        function(x, y) 3 * lambda_n * abundance * x^2
      )
    }
    pp <- spatstat.random::rmpoispp(intensities, types = mark_levels, win = wm)
    return(make_pattern(pp$x, pp$y, spatstat.geom::marks(pp) == "immune"))
  }

  # scSpatialSIM uses [0, 10]^2 internally; return coordinates divided by 10.
  sim <- scSpatialSIM::CreateSimulationObject(sims = 1, cell_types = 1,
    window = spatstat.geom::owin(c(0, 10), c(0, 10)))
  intensity <- lambda_n / 100
  if (type == "inhomx2") {
    intensity <- function(x, y) (lambda_n / 100) * 3 * (x / 10)^2
  }
  sim <- scSpatialSIM::GenerateSpatialPattern(sim, lambda = intensity)
  cells <- sim@Patterns[[1L]]
  if (nrow(cells) == 0L) return(empty_pattern())

  # Generate hole flags first. For clust, apply them after uniform thinning.
  keep <- rep(TRUE, nrow(cells))
  if (type == "inhomholes") {
    # Five hole kernels with axis widths 0.10--0.25 in the returned unit square.
    sim <- .simulate_generate_holes(sim, sdmin = 1, sdmax = 2.5, hole_prob = c(.4, .5),
                                    step_size = 0.1, cores = 1, use_window = TRUE)
    cells <- sim@`Spatial Files`[[1L]]
    keep <- cells[["Hole Assignment"]] == "Keep"
  }
  n_keep <- sum(keep)
  if (n_keep == 0L) return(empty_pattern())

  if (clustered && nrow(cells) >= 2L && abundance > 0 && abundance < 1) {
    kernel_sd <- 10 * sd
    sim <- .simulate_generate_cell_positivity(sim, k = k,
      sdmin = kernel_sd, sdmax = kernel_sd, step_size = 0.1, cores = 1,
      probs = c(0, 1), use_window = TRUE)
    cells <- sim@`Spatial Files`[[1L]]
    if (any(!is.finite(cells[["Cell 1 Probability"]]))) {
      stop("scSpatialSIM produced non-finite immune probabilities.")
    }
    is_immune <- cells[["Cell 1 Assignment"]] == "Positive"
    if (mean(is_immune) > abundance) {
      n_thin <- round((mean(is_immune) - abundance) * length(is_immune))
      candidates <- which(is_immune)
      is_immune[candidates[sample.int(length(candidates), n_thin)]] <- FALSE
    }
    is_immune <- is_immune[keep]
  } else {
    is_immune <- stats::rbinom(n_keep, size = 1, prob = abundance) == 1L
  }
  make_pattern(cells$x[keep] / 10, cells$y[keep] / 10, is_immune)
}

# Mixed-mode preference: maximum of k isotropic kernels, rescaled over cells.
.simulate_compartment_surface <- function(x, y, k, sd) {
  cx <- stats::runif(k)
  cy <- stats::runif(k)
  raw <- numeric(length(x))
  for (j in seq_len(k)) {
    raw <- pmax(raw, exp(-((x - cx[j])^2 + (y - cy[j])^2) / sd^2))
  }
  if (max(raw) == min(raw)) return(rep(1, length(x)))
  (raw - min(raw)) / (max(raw) - min(raw))
}

# Visit cells in weighted random order and accept only unblocked candidates.
# This is sequential selection, not uniform sampling of all feasible m-subsets.
.simulate_spaced_labels <- function(ppp_obj, m, delta, weight = NULL) {
  n <- spatstat.geom::npoints(ppp_obj)
  if (length(m) != 1L || !is.numeric(m) || !is.finite(m) ||
      m != floor(m) || m < 2 || m >= n) {
    stop("m must be an integer with 2 <= m < number of cells.")
  }
  if (length(delta) != 1L || !is.numeric(delta) || !is.finite(delta) || delta < 0) {
    stop("delta must be one finite non-negative number.")
  }
  if (is.null(weight)) weight <- rep(1, n)
  if (!is.numeric(weight) || length(weight) != n || any(!is.finite(weight)) ||
      any(weight < 0) || sum(weight > 0) < m) {
    stop("weight must be non-negative, one value per cell, with at least m positive.")
  }
  # Draw all n uniforms as before, but never accept a zero-weight candidate.
  u <- stats::runif(n)
  keys <- rep(-Inf, n)
  positive <- weight > 0
  keys[positive] <- log(u[positive]) / weight[positive]
  visit <- order(keys, decreasing = TRUE)
  visit <- visit[positive[visit]]
  neighbours <- NULL
  if (delta > 0) {
    cp <- spatstat.geom::closepairs(ppp_obj, delta, twice = TRUE, what = "indices")
    neighbours <- split(cp$j, factor(cp$i, levels = seq_len(n)))
  }
  blocked <- logical(n)
  chosen <- integer(m)
  count <- 0L
  for (i in visit) {
    if (blocked[i]) next
    count <- count + 1L
    chosen[count] <- i
    if (count == m) break
    if (delta > 0) blocked[neighbours[[i]]] <- TRUE
  }
  if (count < m) {
    stop(sprintf("Only %d of %d cells could be placed at delta = %.4f; lower kappa.",
                 count, m, delta))
  }
  is_immune <- logical(n)
  is_immune[chosen] <- TRUE
  spatstat.geom::marks(ppp_obj) <- factor(ifelse(is_immune, "immune", "background"),
                                         levels = c("background", "immune"))
  ppp_obj
}

simulate_points <- function(lambda_n, abundance, type = "hom", immune = "null",
                            sd = 0.18, k = 7L, kappa = 0.8, eta = 0.8) {
  if (!is.numeric(lambda_n) || length(lambda_n) != 1L ||
      !is.finite(lambda_n) || lambda_n < 0) {
    stop("lambda_n must be one finite, non-negative number.")
  }
  if (!is.numeric(abundance) || length(abundance) != 1L ||
      !is.finite(abundance) || abundance < 0 || abundance > 1) {
    stop("abundance must be one finite number between 0 and 1.")
  }
  if (!is.character(type) || length(type) != 1L || is.na(type) ||
      !type %in% c("hom", "inhomx2", "inhomholes")) {
    stop("type must be hom, inhomx2, or inhomholes.")
  }
  if (!is.character(immune) || length(immune) != 1L || is.na(immune) ||
      !immune %in% c("null", "clust", "inhib", "mixed")) {
    stop("immune must be null, clust, inhib, or mixed.")
  }
  if (immune %in% c("clust", "mixed")) {
    if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
        k < 1 || k != floor(k) || k > .Machine$integer.max) {
      stop("k must be one positive integer.")
    }
    if (!is.numeric(sd) || length(sd) != 1L || !is.finite(sd) || sd <= 0) {
      stop("sd must be one finite positive number.")
    }
  }
  if (immune %in% c("inhib", "mixed") &&
      (!is.numeric(kappa) || length(kappa) != 1L || !is.finite(kappa) || kappa < 0)) {
    stop("kappa must be one finite non-negative number.")
  }
  if (immune == "mixed") {
    if (!is.numeric(eta) || length(eta) != 1L || !is.finite(eta) || eta < 0 || eta > 1) {
      stop("eta must be one finite number between 0 and 1.")
    }
  }
  required <- c("spatstat.geom", "spatstat.random")
  if (immune == "clust" || type == "inhomholes") required <- c(required, "scSpatialSIM")
  missing_packages <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages)) stop("Missing packages: ", paste(missing_packages, collapse = ", "))

  pp <- .simulate_base_points(lambda_n, abundance, type, immune == "clust", sd, k)
  if (immune %in% c("null", "clust")) return(pp)

  # Relabel the null pattern exactly as the former label_alternatives functions.
  # Holes have already been applied, so the count uses the final cell population.
  n <- spatstat.geom::npoints(pp)
  m <- max(2L, as.integer(round(abundance * n)))
  if (m >= n) stop("inhib and mixed require 2 <= target immune count < number of cells.")
  area <- spatstat.geom::area.owin(spatstat.geom::Window(pp))
  delta <- kappa * 0.5 * sqrt(area / m)
  weight <- NULL
  if (immune == "mixed") {
    surface <- .simulate_compartment_surface(pp$x, pp$y, k, sd)
    weight <- (1 - eta) + eta * surface
  }
  .simulate_spaced_labels(pp, m, delta, weight)
}
