# Summarize the simulated cell counts with R's default sample quantiles.
target_counts <- function(folder, suite) {
  files <- list.files(folder, "^samples_condition_[0-9]+[.]csv$", recursive = TRUE,
                      full.names = TRUE)
  stopifnot(length(files) == if (suite == "power") 387L else 45L)
  describe <- function(x, label) {
    setNames(as.list(unname(quantile(x))), paste0(label, c("_min","_q1","_median","_q3","_max")))
  }
  rows <- lapply(files, function(file) {
    a <- read.csv(file, na.strings = "NA")
    i <- as.integer(sub("^samples_condition_([0-9]+)[.]csv$", "\\1", basename(file)))
    if (suite == "type1error") {
      a$experiment <- "null"
      a$row_id <- a$sd <- a$k <- a$kappa <- a$eta <- NA
    }
    data.frame(scenario_id = sprintf("%s_%03d", suite, i), condition_id = i,
               a[1,c("experiment","row_id","lambda_n","abundance","type","immune",
                     "sd","k","kappa","eta")],
               n_sim = nrow(a), n_untestable = sum(is.na(a$p_multi)),
               describe(a$n_points, "pooled"), describe(a$n_immune, "target"))
  })
  out <- do.call(rbind, rows)
  out[order(out$condition_id),]
}
