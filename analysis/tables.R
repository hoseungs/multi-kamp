# Extract the two survival tables from saved results or from a new run.
source("analysis/source/survival_tables.R")
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1L] else "analysis/results"
dir.create("output", showWarnings = FALSE)
tables <- list(
  Table_S3 = table_s3(read.csv(file.path(input, "cox_pvalues.csv"))),
  Table_S4 = table_s4(read.csv(file.path(input, "HGSOC_Cox_results.csv")))
)
for (name in names(tables)) {
  print(tables[[name]], row.names = FALSE)
  write.csv(tables[[name]], file.path("output", paste0(name, ".csv")), row.names = FALSE)
}
