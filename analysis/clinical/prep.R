prepare <- function(input) {
  load(input, envir = environment())
  cells <- as.data.frame(ovarian_df)
  columns <- c("sample_id","survival_time","death","age_at_diagnosis","stage_bin")
  cells <- cells[cells$primary == 1 & cells$tissue_category == "Tumor",
                 c(columns,"x","y","phenotype_cd19","phenotype_cd8","phenotype_cd3","phenotype_cd68")]
  cells$target <- with(cells, phenotype_cd19 == "CD19+" | phenotype_cd8 == "CD8+" |
                               phenotype_cd3 == "CD3+" | phenotype_cd68 == "CD68+")
  clinical <- unique(cells[columns])
  stopifnot(!anyNA(clinical), !anyNA(cells$target), !anyDuplicated(clinical$sample_id),
            nrow(clinical) == 103L, sum(clinical$death) == 67L)
  samples <- split(cells[c("x", "y", "target")], cells$sample_id)
  samples <- unname(samples[as.character(clinical$sample_id)])
  clinical$fraction <- vapply(samples, function(z) mean(z$target), 0.0)
  list(samples=samples,clinical=clinical)
}
