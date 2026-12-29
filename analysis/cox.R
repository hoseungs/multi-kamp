# Section 5.2. Use the paired simulation scores or regenerate the original cohorts.
suppressPackageStartupMessages(library(survival))
source("analysis/source/kamp_cct.R")
source("analysis/source/survival_tables.R")
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) match.arg(args[1], c("refit", "simulate")) else "refit"
workers <- if (length(args) > 1L) as.integer(args[2]) else 4L
n <- if (length(args) > 2L) as.integer(args[3]) else 1000L
stopifnot(workers >= 1L, n >= 1L, n <= 1000L)
if (.Platform$OS.type == "windows") workers <- 1L
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
radii <- c(.05, .10, .15, .20, .25)
d_names <- sprintf("D%02d", round(100*radii))
l_names <- sprintf("L%02d", round(100*radii))
methods <- c(sprintf("KAMP (r=%.2f)", radii), "KAMP-CCT",
             "Multi-KAMP, Q", "Multi-KAMP, log(1+Q)", "SPOT")
if (mode == "simulate") {
  source("analysis/source/cox/cohort.R")
} else {
  dat <- read.csv("analysis/results/cox_scores.csv.gz", nrows = n*100)
  stopifnot(identical(dat$id, rep(seq_len(n), each = 100)), all(dat$m >= 2))
}

# Use the same convergence check as in the original Cox runs.
wald <- function(y, x) {
  fit <- function(z, ctl) withCallingHandlers(
    coxph(y ~ z, ties = "efron", singular.ok = FALSE, control = ctl),
    warning = function(w) stop(conditionMessage(w), call. = FALSE))
  mod <- tryCatch(fit(x, coxph.control()), error = function(e) {
    if (!grepl("coefficient may be infinite|Loglik converged", conditionMessage(e))) stop(e)
    fit(as.numeric(scale(x)), coxph.control(eps = 1e-12, iter.max = 50L, toler.chol = 1e-14))
  })
  z <- unname(coef(mod) / sqrt(vcov(mod)[1,1]))
  stopifnot(is.finite(z))
  2 * pnorm(-abs(z))
}

one_cohort <- function(i) {
  d <- if (mode == "simulate") generate_cohort(i) else dat[100*(i-1)+seq_len(100), ]
  eligible <- colMeans(d[l_names] > 0) >= .20
  stopifnot(any(eligible), all(d$id == i))
  test <- function(y) {
    p <- vapply(d[d_names], function(x) wald(y, x), numeric(1))
    pL <- vapply(d[l_names[eligible]], function(x) wald(y, x), numeric(1))
    unname(c(p, kamp_cct_pvalue(p), wald(y, d$Q), wald(y, log1p(d$Q)), kamp_cct_pvalue(pL)))
  }
  data.frame(id = i, method = methods,
             p_null = test(Surv(d$time_null, d$event_null)),
             p_alternative = test(Surv(d$time_alternative, d$event_alternative)))
}

jobs <- parallel::mclapply(seq_len(n), one_cohort, mc.cores = min(workers, n), mc.set.seed = FALSE)
stopifnot(all(vapply(jobs, is.data.frame, logical(1))))
p <- do.call(rbind, jobs)
tab <- table_s3(p)
dest <- if (n == 1000L) "output" else file.path("output", paste0("pilot_", n))
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
write.csv(p, file.path(dest, "cox_pvalues.csv"), row.names = FALSE)
write.csv(tab, file.path(dest, "Table_S3.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
