# Evaluate two-sided single-radius/min-p/CCT tests and omnibus Multi-KAMP under random labeling.
# Each sample's spatial summaries are computed once; plot rows are abundances and columns are backgrounds.
# Run: source("analysis/source/type1error_assessment/type1error_assessment.R", encoding = "UTF-8")
# CSV and PNG outputs go to output/type1error_assessment_two_sided.
# Each run starts from the beginning.
# To load functions only, set options(kamp.type1.load_only = TRUE) before source().

.type1_source_dir <- local({
  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile,
                  character(1))
  paths <- paths[nzchar(paths)]
  if (!length(paths)) {
    paths <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  }
  dirname(normalizePath(tail(paths, 1L), mustWork = TRUE))
})
.type1_simulator_path <- file.path(dirname(.type1_source_dir), "simulate_points.R")
source(.type1_simulator_path, local = TRUE, encoding = "UTF-8")
.type1_simulator_md5 <- unname(tools::md5sum(.type1_simulator_path))
source(file.path(.type1_source_dir, "get_KAMP_pvalues.R"), local = TRUE, encoding = "UTF-8")
.type1_test_definition <- "gaussian_two_sided_chi_square_omnibus_cct_v2"
.type1_test_paths <- c(file.path(.type1_source_dir,
                                c("get_KAMP_pvalues.R", "kamp_moments.R", "kamp_pair_sums.cpp")),
                       file.path(dirname(.type1_source_dir), "kamp_cct.R"))
.type1_test_md5 <- tools::md5sum(.type1_test_paths)

# Experiment settings: change abundances and nsim here.
type1_settings <- list(
  lambda_values = c(1000, 2000, 3000, 4000, 5000),
  abundances = c(0.01, 0.05, 0.10),
  types = c("hom", "inhomx2", "inhomholes"),
  nsim = 3000L,                   # Independent null samples per condition
  immune = "null",                # Fixed null labeling mode
  rvalue = c(0.05, 0.10, 0.15, 0.20, 0.25), # Individual-radius KAMP plus Multi over all radii
  alpha = 0.05,
  test_definition = .type1_test_definition,
  seed = 225954,
  workers = local({              # Independent R workers; 1 runs sequentially
    cores <- parallel::detectCores(logical = FALSE)
    if (is.na(cores)) 2L else max(1L, min(12L, cores - 1L))
  }),
  batch_size = 200L,              # Save p-values and report progress after each batch
  show_plot = interactive(),
  output_dir = file.path(dirname(dirname(.type1_source_dir)), "output", "type1error_assessment_two_sided")
)

plot_type1_error <- function(summary, config) {
  required <- c("type", "abundance", "lambda_n", "method", "type1_error")
  if (!all(required %in% names(summary))) stop("Type I error summary is missing required columns.")
  methods <- c("Multi-KAMP", "KAMP-minP w/ Bonferroni", "CCT")
  plotted <- summary[summary$method %in% methods, , drop = FALSE]
  if (any(!is.finite(plotted$type1_error)) ||
      any(plotted$type1_error < 0 | plotted$type1_error > 1)) {
    stop("Type I error values must be finite and between 0 and 1.")
  }
  if (!setequal(plotted$method, methods)) {
    stop("Summary methods do not match the two-sided Type I assessment.")
  }
  select_curve <- function(curve) {
    if (nrow(curve) != length(config$lambda_values) || anyDuplicated(curve$lambda_n) ||
        !setequal(curve$lambda_n, config$lambda_values)) {
      stop("Each Type I error curve must contain every lambda value exactly once.")
    }
    curve[match(config$lambda_values, curve$lambda_n), , drop = FALSE]
  }
  colors <- c("#7B2CBF", "#2CA02C", "#E6B800")
  symbols <- c(16, 18, 17)
  widths <- c(2.5, 2.2, 2.2)
  line_types <- c(1, 2, 3)
  type_names <- c(hom = "Homogeneous", inhomx2 = "Inhomogeneous (x^2)",
                  inhomholes = "Inhomogeneous (holes)")
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mfrow = c(length(config$abundances), length(config$types)), cex = 1, mex = 1,
      mar = c(3.6, 3.5, 2.1, 0.65), oma = c(4.5, 3.6, 1.8, 0.2),
      mgp = c(2.2, 0.65, 0), xaxs = "i", yaxs = "i")
  ymax <- min(1, max(0.10, plotted$type1_error * 1.15, config$alpha * 1.2))
  xrange <- range(config$lambda_values)
  padding <- if (diff(xrange) > 0) 0.045 * diff(xrange) else max(50, .05 * xrange[1L])
  yticks <- pretty(c(0, ymax), n = 5)
  yticks <- yticks[yticks >= 0 & yticks <= ymax]
  for (row in seq_along(config$abundances)) {
    abundance <- config$abundances[row]
    for (column in seq_along(config$types)) {
      type <- config$types[column]
      panel <- plotted[plotted$type == type & plotted$abundance == abundance, , drop = FALSE]
      plot(NA_real_, NA_real_, type = "n", xlim = xrange + c(-padding, padding), ylim = c(0, ymax),
           xlab = if (row == length(config$abundances)) expression(lambda[n]~("\u00d7"~10^3)) else "",
           ylab = if (column == 1L) "Type I error" else "", xaxt = "n", yaxt = "n",
           main = if (row == 1L) unname(type_names[type]) else "", cex.main = .95)
      abline(h = yticks, col = "grey92")
      abline(v = config$lambda_values, col = "grey96")
      axis(1, at = config$lambda_values, labels = config$lambda_values / 1000,
           cex.axis = .85)
      axis(2, at = yticks, las = 1, cex.axis = .85)
      box()
      abline(h = config$alpha, lty = 3, col = "grey45")
      for (j in rev(seq_along(methods))) {
        curve <- select_curve(panel[panel$method == methods[j], , drop = FALSE])
        lines(curve$lambda_n, curve$type1_error, type = "b", col = colors[j],
              pch = symbols[j], lty = line_types[j], lwd = widths[j], cex = .8)
      }
    }
    mtext(bquote(pi == .(abundance)),
          side = 2, outer = TRUE, at = 1 - (row - .5) / length(config$abundances),
          line = 1.5, font = 2, cex = 1.05)
  }
  mtext(bquote(alpha == .(config$alpha)), side = 3, outer = TRUE,
        line = .4, cex = .95)
  legend_fraction <- min(.15, .75 / par("din")[2L])
  par(fig = c(0, 1, 0, legend_fraction), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
  plot.new()
  legend("center", methods, col = colors, pch = symbols, lty = line_types,
         lwd = widths, ncol = length(methods),
         bty = "n", cex = .95, x.intersp = .8, y.intersp = 1.05)
  invisible(summary)
}

# Per-sample seeds make results independent of worker count and batch size.
.type1_run_batch <- function(replicates, condition, condition_id, config) {
  single_columns <- if (length(config$rvalue) == 1L) "p_single" else
    paste0("p_single_", seq_along(config$rvalue))
  base_columns <- c(single_columns, "p_multi")
  p_columns <- c(base_columns, "p_bonferroni", "p_cct")
  rows <- lapply(replicates, function(b) {
    seed <- as.integer(config$seed + (condition_id - 1) * config$nsim + b)
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    tryCatch({
      pp <- suppressMessages(simulate_points(condition$lambda_n, condition$abundance,
                                             type = condition$type, immune = "null"))
      n_points <- spatstat.geom::npoints(pp)
      n_immune <- sum(spatstat.geom::marks(pp) == "immune")
      pvalues <- setNames(rep(NA_real_, length(p_columns)), p_columns)
      # Keep untestable samples in the denominator as non-rejections; never redraw.
      if (n_points >= 4 && n_immune >= 2 && n_immune < n_points) {
        pvalues <- get_KAMP_pvalues(pp, rvalue = config$rvalue,
                                    single_rvalue = config$rvalue)
        if (!identical(names(pvalues), base_columns) || any(!is.finite(pvalues)) ||
            any(pvalues < 0 | pvalues > 1)) stop("Invalid Type I assessment p-values.")
        pvalues <- c(pvalues, p_bonferroni = min(1, length(config$rvalue) *
                                                  min(pvalues[single_columns])),
                     p_cct = kamp_cct_pvalue(pvalues[single_columns]))
      }
      data.frame(replicate = b, seed = seed, condition, n_points = n_points,
                 n_immune = n_immune, as.list(pvalues), row.names = NULL)
    }, error = function(e) {
      stop(sprintf("Condition %d, sample %d, seed %d: %s", condition_id, b, seed,
                   conditionMessage(e)), call. = FALSE)
    })
  })
  do.call(rbind, rows)
}

run_type1_assessment <- function(config = type1_settings) {
  if (!identical(config$immune, "null")) stop("Type I assessment requires immune='null'.")
  if (!identical(config$test_definition, .type1_test_definition)) {
    stop("Type I assessment requires the current two-sided test definition.")
  }
  for (key in c("lambda_values", "abundances")) {
    value <- config[[key]]
    if (!is.numeric(value) || !is.null(dim(value)) || !length(value) || any(!is.finite(value)) ||
        any(value <= 0) || any(diff(value) <= 0)) {
      stop(key, " must contain finite, positive, strictly increasing values.")
    }
  }
  if (any(config$abundances >= 1)) stop("abundances must be strictly between 0 and 1.")
  if (!is.character(config$types) || !length(config$types) || anyNA(config$types) ||
      anyDuplicated(config$types) || any(!config$types %in% c("hom", "inhomx2", "inhomholes"))) {
    stop("types must contain hom, inhomx2, and/or inhomholes without duplicates.")
  }
  if (!is.numeric(config$rvalue) || !is.null(dim(config$rvalue)) || !length(config$rvalue) ||
      any(!is.finite(config$rvalue)) || any(config$rvalue <= 0) || any(diff(config$rvalue) <= 0)) {
    stop("rvalue must contain finite, positive, strictly increasing radii.")
  }
  for (key in c("nsim", "workers", "batch_size")) {
    value <- config[[key]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value != floor(value)) {
      stop(key, " must be a positive integer.")
    }
  }
  stopifnot(length(config$alpha) == 1L, is.finite(config$alpha), config$alpha > 0, config$alpha < 1,
            length(config$seed) == 1L, is.finite(config$seed))
  conditions <- expand.grid(lambda_n = config$lambda_values, abundance = config$abundances,
                            type = config$types, immune = "null", stringsAsFactors = FALSE)
  stopifnot(nrow(conditions) > 0, config$seed >= 0, config$seed == floor(config$seed),
            config$seed + nrow(conditions) * config$nsim <= .Machine$integer.max)
  started <- proc.time()[["elapsed"]]
  config$simulator_md5 <- unname(tools::md5sum(.type1_simulator_path))
  if (!identical(config$simulator_md5, .type1_simulator_md5)) {
    stop("simulate_points.R changed after loading; source type1error_assessment.R again.")
  }
  config$test_md5 <- tools::md5sum(.type1_test_paths)
  if (!identical(config$test_md5, .type1_test_md5)) {
    stop("KAMP test helpers changed after loading; source type1error_assessment.R again.")
  }
  max_edge_weight <- spatstat.geom::spatstat.options("maxedgewt")
  config$max_edge_weight <- max_edge_weight
  existing_settings <- file.path(config$output_dir, "settings.rds")
  if (file.exists(existing_settings)) {
    saved <- readRDS(existing_settings)
    scientific <- c("lambda_values", "abundances", "types", "nsim", "rvalue", "alpha", "seed",
                    "immune", "max_edge_weight", "test_definition", "test_md5")
    compatible <- identical(saved$simulator_md5, config$simulator_md5) &&
      all(vapply(scientific, function(name) {
        a <- saved[[name]]; b <- config[[name]]
        if (is.numeric(a) && is.numeric(b)) identical(as.numeric(a), as.numeric(b)) else identical(a, b)
      }, logical(1)))
    if (!compatible) stop("Output contains incompatible simulator/settings data; choose a new output_dir.")
  }
  cache_dir <- getOption("kamp.cache_dir", file.path(tempdir(), "kamp_rcpp"))
  backend <- initialize_kamp_backend(cache_dir = cache_dir)
  workers <- min(as.integer(config$workers), as.integer(config$nsim), as.integer(config$batch_size))
  cl <- NULL
  if (workers > 1L) {
    cl <- tryCatch(parallel::makePSOCKcluster(workers), error = function(e) {
      warning("Parallel workers unavailable; running sequentially: ", conditionMessage(e),
              call. = FALSE)
      NULL
    })
    if (is.null(cl)) {
      workers <- 1L
    } else {
      on.exit(parallel::stopCluster(cl), add = TRUE)
      # Use worker globals instead of serializing a local source environment with C++ pointers.
      worker_batch <- .type1_run_batch
      environment(worker_batch) <- .GlobalEnv
      worker_setup <- function(source_dir, cache_dir, backend, max_edge_weight, batch) {
        options(kamp.cache_dir = cache_dir, kamp.backend = backend)
        spatstat.geom::spatstat.options(maxedgewt = max_edge_weight)
        source(file.path(dirname(source_dir), "simulate_points.R"), encoding = "UTF-8")
        source(file.path(source_dir, "get_KAMP_pvalues.R"), encoding = "UTF-8")
        assign(".type1_run_batch", batch, envir = .GlobalEnv)
        initialize_kamp_backend(cache_dir = cache_dir)
      }
      environment(worker_setup) <- .GlobalEnv
      # Initialize sequentially because sourceCpp updates the shared cache; sampling is parallel.
      worker_backends <- vapply(seq_along(cl), function(j) {
        parallel::clusterCall(cl[j], worker_setup, .type1_source_dir, cache_dir, backend,
                              max_edge_weight, worker_batch)[[1L]]
      }, character(1))
      stopifnot(all(worker_backends == backend))
    }
  }
  dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(config, file.path(config$output_dir, "settings.rds"))
  summaries <- vector("list", nrow(conditions))
  methods <- c(paste0("single-KAMP (r = ", as.character(config$rvalue), ")"),
               "Multi-KAMP", "KAMP-minP w/ Bonferroni", "CCT")
  single_columns <- if (length(config$rvalue) == 1L) "p_single" else
    paste0("p_single_", seq_along(config$rvalue))
  p_columns <- c(single_columns, "p_multi", "p_bonferroni", "p_cct")
  cat(sprintf("%d conditions x %d samples; backend=%s, workers=%d.\n",
              nrow(conditions), config$nsim, backend, workers))
  sampling_started <- proc.time()[["elapsed"]]

  for (i in seq_len(nrow(conditions))) {
    condition <- conditions[i, ]
    raw <- NULL
    for (first in seq.int(1L, config$nsim, by = config$batch_size)) {
      indices <- seq.int(first, min(config$nsim, first + config$batch_size - 1L))
      if (is.null(cl)) {
        batch <- .type1_run_batch(indices, condition, i, config)
      } else {
        chunks <- split(indices, rep(seq_len(min(workers, length(indices))), length.out = length(indices)))
        batch <- do.call(rbind, parallel::parLapply(cl, chunks, ".type1_run_batch",
                                                  condition = condition, condition_id = i, config = config))
        batch <- batch[order(batch$replicate), ]
      }
      raw <- rbind(raw, batch)
      write.csv(raw, file.path(config$output_dir, sprintf("samples_condition_%03d.csv", i)),
                row.names = FALSE)
      cat(sprintf("[%d/%d] %s, abundance=%g, lambda=%g: %d/%d (%.1f min)\n",
                  i, nrow(conditions), condition$type, condition$abundance,
                  condition$lambda_n, nrow(raw), config$nsim,
                  (proc.time()[["elapsed"]] - started) / 60))
      flush.console()
    }
    pvalues <- raw[, p_columns, drop = FALSE]
    n_reject <- colSums(pvalues < config$alpha, na.rm = TRUE)
    summaries[[i]] <- data.frame(condition, method = methods,
                                 radius = c(config$rvalue, NA_real_, NA_real_, NA_real_), n_total = config$nsim,
                                 n_not_testable = unname(colSums(is.na(pvalues))),
                                 n_reject = unname(n_reject),
                                 type1_error = unname(n_reject) / config$nsim,
                                 row.names = NULL)
    write.csv(do.call(rbind, summaries[seq_len(i)]),
              file.path(config$output_dir, "type1error_summary.csv"), row.names = FALSE)
  }
  sampling_seconds <- proc.time()[["elapsed"]] - sampling_started
  summary <- do.call(rbind, summaries)
  if (!identical(config$simulator_md5, unname(tools::md5sum(.type1_simulator_path))) ||
      !identical(config$test_md5, tools::md5sum(.type1_test_paths))) {
    stop("Simulation/testing files changed during the run.")
  }
  png_path <- file.path(config$output_dir, "type1error.png")
  png(png_path, width = max(1400, 700 * length(config$types)),
      height = 400 + 500 * length(config$abundances), res = 150)
  tryCatch(plot_type1_error(summary, config), finally = dev.off())
  if (config$show_plot) {
    tryCatch(plot_type1_error(summary, config), error = function(e) message("Plot saved: ", png_path))
  }
  timing <- data.frame(samples = nrow(conditions) * config$nsim, workers = workers,
                       backend = backend, setup_seconds = sampling_started - started,
                       sampling_seconds = sampling_seconds,
                       elapsed_seconds = proc.time()[["elapsed"]] - started)
  write.csv(timing, file.path(config$output_dir, "timing.csv"), row.names = FALSE)
  print(summary, row.names = FALSE)
  cat(sprintf("Finished in %.1f minutes.\n", timing$elapsed_seconds / 60))
  invisible(list(summary = summary, plots = list(png = png_path), config = config, timing = timing))
}

if (!isTRUE(getOption("kamp.type1.load_only", FALSE))) {
  type1_result <- run_type1_assessment()
}
