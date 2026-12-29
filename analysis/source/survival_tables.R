# Supplement B.3 and C. The single-radius display follows Table S3.
table_s3 <- function(p) {
  order <- c("Multi-KAMP, Q", "Multi-KAMP, log(1+Q)", "KAMP-CCT", "SPOT",
             sprintf("KAMP (r=%.2f)", c(.05, .15, .25)))
  out <- lapply(order, function(method) {
    z <- p[p$method == method, ]
    stopifnot(nrow(z) > 0L, !anyDuplicated(z$id), setequal(z$id, p$id),
              all(is.finite(z$p_null)), all(is.finite(z$p_alternative)))
    data.frame(method, type_I_error_pct = 100 * mean(z$p_null < .05),
               power_pct = 100 * mean(z$p_alternative < .05))
  })
  do.call(rbind, out)
}

table_s4 <- function(estimates) {
  out <- estimates[match(c("Q", "log1pQ"), estimates$method), ]
  stopifnot(all(out$n == 103), all(out$deaths == 67), !anyNA(out))
  out$method <- c("Q", "log(1+Q)")
  out[c("HR", "lower95", "upper95")] <- round(out[c("HR", "lower95", "upper95")], 3)
  out$p_value <- round(out$p_value, 4)
  out
}
