# Section 4.1. Preserve the full grid and the seeds of the archived experiments.
# Rscript --vanilla analysis/spatial.R both 4
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) match.arg(args[1], c("type1", "power", "both")) else "both"
workers <- if (length(args) > 1L) as.integer(args[2L]) else 4L
stopifnot(is.finite(workers), workers >= 1L)
src <- "analysis/source"
source(file.path(src, "counts.R"))
dest <- "output"
dir.create(dest, showWarnings = FALSE)
deps <- c("spatstat.geom", "spatstat.random", "scSpatialSIM", "Rcpp")
missing <- deps[!vapply(deps, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
options(kamp.power.load_only = TRUE, kamp.type1.load_only = TRUE, kamp.backend = "cpp")
spatstat.geom::spatstat.options(maxedgewt = 100)
save_suite <- function(cfg, suite) {
  file <- paste0(suite, "_summary.csv")
  stopifnot(file.copy(file.path(cfg$output_dir, file), file.path(dest, file), overwrite = TRUE))
  counts <- target_counts(cfg$output_dir, suite)
  write.csv(counts, file.path(cfg$output_dir, "counts.csv"), row.names = FALSE)
}

# The order of conditions determines the per-replicate random seeds.
configure <- function(cfg, suite) {
  cfg$lambda_values <- seq(1000, 5000, by = 1000)
  cfg$abundances <- c(.01, .05, .10)
  cfg$types <- c("hom", "inhomx2", "inhomholes")
  cfg$rvalue <- c(.05, .10, .15, .20, .25)
  cfg$alpha <- .05
  cfg$show_plot <- FALSE
  cfg$workers <- workers
  cfg$output_dir <- file.path(dest, paste0(suite, "_assessment_two_sided"))
  cfg
}

if (mode %in% c("power", "both")) {
  source(file.path(src, "power_assessment", "power_assessment.R"), encoding = "UTF-8")
  cfg <- configure(power_settings, "power")
  cfg$nsim <- 1000L
  cfg$seed <- 51138
  cfg$cluster_params <- data.frame(sd = c(.03, .105, .18), k = c(50L, 25L, 25L))
  cfg$sweep_scenarios <- data.frame(lambda_n = c(2000, 5000), abundance = c(.10, .05))
  cfg$kappa_values <- (0:20) / 20
  cfg$mixed_sd <- .05
  cfg$mixed_k <- 20L
  cfg$mixed_eta <- .95
  grid <- .power_conditions(cfg)
  stopifnot(identical(grid$experiment, rep(c("clustered", "inhib", "mixed"),
                                         times = c(135L, 126L, 126L))))
  run_power_assessment(cfg)
  save_suite(cfg, "power")
}

if (mode %in% c("type1", "both")) {
  source(file.path(src, "type1error_assessment", "type1error_assessment.R"), encoding = "UTF-8")
  cfg <- configure(type1_settings, "type1error")
  cfg$nsim <- 3000L
  cfg$seed <- 225954
  cfg$immune <- "null"
  run_type1_assessment(cfg)
  save_suite(cfg, "type1error")
}
parts <- file.path(dest, paste0(c("type1error", "power"), "_assessment_two_sided"), "counts.csv")
if (all(file.exists(parts))) {
  counts <- do.call(rbind, lapply(parts, read.csv))
  write.csv(counts, file.path(dest, "target_counts.csv"), row.names = FALSE, na = "")
}
writeLines(capture.output(sessionInfo()), file.path(dest, "sessionInfo.txt"))
message("Results written to ", dest)
