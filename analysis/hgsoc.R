# Section 5.3, Figure 6 and Table S4
# Rscript analysis/hgsoc.R [path/to/ovarian.RDA] [workers]
# With no arguments, download the public data into R's temporary directory.
suppressPackageStartupMessages({
  library(spatstat.geom)
  library(spatstat.explore)
  library(survival)
})
source("analysis/clinical/prep.R")
source("analysis/source/type1error_assessment/kamp_moments.R")
source("analysis/source/kamp_cct.R")
source("analysis/clinical/polygon_pairs.R")

fetch_data <- function() {
  url <- paste0("https://raw.githubusercontent.com/julia-wrobel/MI_tutorial/",
                "15e91f0ecb8d5be1e5747c91aaac358dbfdd6cc0/Data/ovarian.RDA")
  path <- tempfile(fileext = ".RDA")
  options(timeout = max(300, getOption("timeout")))
  ok <- tryCatch(suppressWarnings(download.file(url, path, mode = "wb", quiet = TRUE)) == 0L,
                 error = function(e) FALSE)
  if (!ok && nzchar(Sys.which("curl"))) {
    ok <- system2("curl", c("-fsSL", "--max-time", "300", "-o", shQuote(path), shQuote(url))) == 0L
  }
  if (!ok) stop("Download failed. Supply a local copy of ovarian.RDA from ", url)
  stopifnot(unname(tools::md5sum(path)) == "3543ee710fcdbdd5e8db8d4708bf8027")
  path
}

compile_pairs <- function() {
  src <- normalizePath("analysis/clinical/polygon_pairs.cpp", mustWork = TRUE)
  td <- tempfile("mk_refit")
  dir.create(td)
  stopifnot(file.copy(src, td))
  old <- setwd(td)
  on.exit(setwd(old))
  cmd <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
  status <- system2(cmd, c("CMD","SHLIB","polygon_pairs.cpp"))
  if (status != 0L) stop("R CMD SHLIB failed. Install C++ build tools for R.")
  dyn.load(file.path(td, paste0("polygon_pairs", .Platform$dynlib.ext)))
}

# Panel A retains the original unrounded radii greater than 5. Panel B
# uses the five exact radii for both Multi-KAMP and SPOT.
figure_grid <- seq(0, 200, length.out = 200)
displayed <- figure_grid > 5
omnibus_radii <- c(20, 40, 80, 120, 200)
spot_grid <- seq(0, 200, by = 20)

score_patient <- function(z) {
  w <- convexhull.xy(z$x, z$y)
  pp <- ppp(z$x, z$y, window = w, marks = factor(ifelse(z$target,"immune","background")))
  immune <- marks(pp) == "immune"
  n <- length(immune)
  m <- sum(immune)
  area <- area.owin(w)
  # Accumulate translation-corrected pair sums once for both panels.
  cov_image <- setcov(w)
  weights <- pmin(area.owin(as.mask(w)) / cov_image$v, spatstat.options("maxedgewt"))
  sums <- polygon_pair_sums(pp$x, pp$y, immune, omnibus_radii, weights,
                            cov_image$xcol[1], cov_image$yrow[1],
                            cov_image$xstep, cov_image$ystep, figure_grid)
  moments <- .kamp_moments_from_sums(sums, omnibus_radii, n, m, area)
  Q <- kamp_multi_result(moments)$X
  L <- Lest(pp[immune], r = spot_grid, correction = "isotropic", nlarge = 10000)$iso
  k <- area * sums$target_grid / (m * (m - 1))
  expected <- area * sums$all_grid / (n * (n - 1))
  c(Q = Q, setNames(moments$khat - moments$expectation, paste0("D", omnibus_radii)),
    setNames(L[match(omnibus_radii, spot_grid)], paste0("L", omnibus_radii)),
    setNames((k - expected)[displayed], paste0("single", which(displayed))),
    setNames((k - pi * figure_grid^2)[displayed], paste0("ordinary", which(displayed))))
}

# Transform Q before standardizing. Each model has one spatial covariate.
estimate <- function(s, clinical) {
  clinical$score <- as.numeric(scale(s))
  f <- coxph(Surv(survival_time, death) ~ age_at_diagnosis + stage_bin + fraction + score,
             data = clinical, ties = "efron", singular.ok = FALSE, na.action = na.fail)
  stopifnot(f$n == 103L, f$nevent == 67L)
  su <- summary(f)
  data.frame(n = f$n, deaths = f$nevent, HR = unname(su$conf.int["score","exp(coef)"]),
             lower95 = unname(su$conf.int["score","lower .95"]),
             upper95 = unname(su$conf.int["score","upper .95"]),
             p_value = unname(su$coefficients["score","Pr(>|z|)"]))
}

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1L] else fetch_data()
cores <- if (length(args) > 1L) as.integer(args[2L]) else 1L
stopifnot(file.exists(input), is.finite(cores), cores >= 1L)
if (.Platform$OS.type == "windows") cores <- 1L
compile_pairs()
spatstat.options(npixel = 128)
dat <- prepare(input)
invisible(gc())
vals <- parallel::mclapply(dat$samples, score_patient, mc.cores = cores)
failed <- vapply(vals, inherits, logical(1), "try-error")
if (any(failed)) stop(as.character(vals[[which(failed)[1L]]]))
scores <- as.data.frame(do.call(rbind, vals))
stopifnot(nrow(scores) == 103L, all(is.finite(as.matrix(scores))), all(scores$Q >= 0))
scores$log1pQ <- log1p(scores$Q)

# Figure 6B and Table S4
L_names <- paste0("L", omnibus_radii)
D_names <- paste0("D", omnibus_radii)
sc <- c("Q", "log1pQ", D_names, L_names)
res <- do.call(rbind, lapply(scores[sc], estimate, clinical = dat$clinical))
keep <- colMeans(scores[L_names] > 0) >= 0.20
if (!any(keep)) stop("No eligible radius for SPOT.")
kamp_cct <- kamp_cct_pvalue(res[D_names,"p_value"])
spot <- kamp_cct_pvalue(res[L_names[keep],"p_value"])
tests <- rbind(data.frame(method = rownames(res), res, row.names = NULL),
               data.frame(method = "KAMP-CCT", n = 103, deaths = 67, HR = NA_real_,
                          lower95 = NA_real_, upper95 = NA_real_, p_value = kamp_cct),
               data.frame(method = "SPOT", n = 103, deaths = 67, HR = NA_real_,
                          lower95 = NA_real_, upper95 = NA_real_, p_value = spot))

# Figure 6A. The multiscale estimates are kept separately in HGSOC_Cox_results.csv.
pointwise <- function(prefix, label) {
  cols <- paste0(prefix, which(displayed))
  p <- vapply(scores[cols], function(s) estimate(s, dat$clinical)$p_value, numeric(1))
  data.frame(method = label, radius = figure_grid[displayed], p_value = unname(p))
}
curves <- rbind(pointwise("single", "Single-KAMP"), pointwise("ordinary", "K"))
dir.create("output", showWarnings = FALSE)
write.csv(curves, "output/HGSOC_pvalues.csv", row.names = FALSE, na = "")
write.csv(tests, "output/HGSOC_Cox_results.csv", row.names = FALSE)
print(tests[tests$method %in% c("Q", "log1pQ", "KAMP-CCT", "SPOT"), ], row.names = FALSE)
