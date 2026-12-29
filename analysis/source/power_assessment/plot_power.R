# Draw one experiment on the current device; the assessment driver saves each figure.
# Single-radius KAMP, min-p Bonferroni and CCT use two-sided p-values.
plot_power <- function(summary, config, experiment = c("clustered", "inhib", "mixed")) {
  experiment <- match.arg(experiment)
  required <- c("experiment", "row_id", "type", "abundance", "lambda_n", "sd", "k",
                "kappa", "eta", "immune", "method", "radius", "n_total", "power")
  if (!all(required %in% names(summary))) stop("Power summary is missing required columns.")
  summary <- summary[!is.na(summary$experiment) & summary$experiment == experiment, , drop = FALSE]
  if (!nrow(summary)) stop("No summary rows for experiment: ", experiment)
  if (any(!is.finite(summary$power)) || any(summary$power < 0 | summary$power > 1) ||
      any(!is.finite(summary$n_total)) || any(summary$n_total < 1)) {
    stop("Power must be finite and in [0, 1], with positive sample counts.")
  }
  immune <- if (experiment == "clustered") "clust" else "mixed"
  if (anyNA(summary$immune) || any(summary$immune != immune)) {
    stop("Summary immune modes do not match the selected experiment.")
  }
  clustered <- experiment == "clustered"
  if (!clustered) {
    expected <- c(eta = if (experiment == "inhib") 0 else config$mixed_eta,
                  sd = config$mixed_sd, k = config$mixed_k)
    for (field in names(expected)) {
      if (any(!is.finite(summary[[field]])) ||
          any(abs(summary[[field]] - expected[[field]]) > 1e-12)) {
        stop("Summary sweep parameters do not match the selected experiment: ", field)
      }
    }
  }
  rows <- if (clustered) config$cluster_params else config$sweep_scenarios
  row_fields <- if (clustered) c("sd", "k") else c("lambda_n", "abundance")
  if (!is.data.frame(rows) || !nrow(rows) || !all(row_fields %in% names(rows)) ||
      anyNA(rows[, row_fields, drop = FALSE]) || anyDuplicated(rows[, row_fields, drop = FALSE])) {
    stop("Plot rows must be complete and unique in cluster_params or sweep_scenarios.")
  }
  n_rows <- nrow(rows)
  n_columns <- length(config$types) * if (clustered) length(config$abundances) else 1L
  xvalues <- if (clustered) config$lambda_values else config$kappa_values
  xfield <- if (clustered) "lambda_n" else "kappa"
  if (!length(xvalues) || any(!is.finite(xvalues)) || any(diff(xvalues) <= 0)) {
    stop("The plotted x values must be finite and strictly increasing.")
  }
  radii <- config$rvalue
  methods <- c("Multi-KAMP", "KAMP-minP w/ Bonferroni", "CCT",
               paste0("single-KAMP (r = ", as.character(radii), ")"))
  colors <- c("#7B2CBF", "#2CA02C", "#E6B800", rep("#80BFE8", length(radii)))
  line_types <- c(1, 2, 3, rep(c(1, 2, 3, 4, 5, 6), length.out = length(radii)))
  point_types <- c(16, 18, 17, rep(c(1, 2, 5, 6, 0, 4), length.out = length(radii)))
  widths <- c(2.5, 2.2, 2.2, rep(1.5, length(radii)))
  # Show individual radii only in the clustered figure.
  draw_order <- c(if (clustered) seq_along(radii) + 3L, 3L, 2L, 1L)
  legend_methods <- sort(draw_order)
  if (anyNA(summary[, c("row_id", "type", "abundance", "method")]) ||
      any(!summary$row_id %in% seq_len(n_rows)) ||
      any(!summary$type %in% config$types) || any(!summary$method %in% methods) ||
      nrow(summary) != n_rows * n_columns * length(xvalues) * length(methods)) {
    stop("Summary rows do not match the configured panels, x values, and methods.")
  }
  for (j in seq_along(radii)) {
    radius <- summary$radius[summary$method == methods[j + 3L]]
    if (anyNA(radius) || any(abs(radius - radii[j]) > 1e-12)) {
      stop("Single-radius method labels do not match their radius values.")
    }
  }
  # Use supplied Wilson limits when available; otherwise obtain them from the counts.
  if (!all(c("ci_low", "ci_high") %in% names(summary))) {
    z <- stats::qnorm(.975)
    denominator <- 1 + z^2 / summary$n_total
    center <- (summary$power + z^2 / (2 * summary$n_total)) / denominator
    half <- z * sqrt(summary$power * (1 - summary$power) / summary$n_total +
                       z^2 / (4 * summary$n_total^2)) / denominator
    summary$ci_low <- pmax(0, center - half)
    summary$ci_high <- pmin(1, center + half)
  }
  if (any(!is.finite(summary$ci_low)) || any(!is.finite(summary$ci_high)) ||
      any(summary$ci_low > summary$power + 1e-12) ||
      any(summary$ci_high < summary$power - 1e-12)) {
    stop("Confidence intervals must contain their power estimates.")
  }
  type_label <- function(type) {
    switch(type, hom = "Homogeneous", inhomx2 = expression(bold("Inhomogeneous (") * bold(x)^2 * bold(")")),
           inhomholes = "Inhomogeneous (holes)", type)
  }
  draw_curves <- function(panel) {
    # Draw individual radii first and Multi last to keep the purple curve visible.
    for (j in draw_order) {
      curve <- panel[panel$method == methods[j], , drop = FALSE]
      curve <- curve[order(curve[[xfield]]), , drop = FALSE]
      if (nrow(curve) != length(xvalues) || anyDuplicated(curve[[xfield]]) ||
          any(!is.finite(curve[[xfield]])) || any(abs(curve[[xfield]] - xvalues) > 1e-12)) {
        stop("Each panel and method must contain the configured x values exactly once.")
      }
      ci_color <- grDevices::adjustcolor(colors[j], alpha.f = .28)
      segments(xvalues, curve$ci_low, xvalues, curve$ci_high, col = ci_color, lwd = .8)
      lines(xvalues, curve$power, type = "b", col = colors[j], lty = line_types[j],
            pch = point_types[j], lwd = widths[j], cex = .78)
    }
  }
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mfrow = c(n_rows, n_columns), cex = 1, mex = 1,
      mar = c(3.3, 3.6, 1.8, .65),
      oma = c(4.2, 3.5, if (clustered) 2.8 else 1.7, .3),
      mgp = c(2.2, .65, 0), xaxs = "i", yaxs = "i")
  xrange <- range(xvalues)
  padding <- if (diff(xrange) > 0) .035 * diff(xrange) else max(.025, .05 * abs(xrange[1L]))
  major_ticks <- if (clustered) xvalues else
    xvalues[abs(xvalues * 10 - round(xvalues * 10)) < 1e-10]
  if (!length(major_ticks)) major_ticks <- xvalues
  for (row in seq_len(n_rows)) {
    row_data <- summary[summary$row_id == row, , drop = FALSE]
    for (field in row_fields) {
      if (anyNA(row_data[[field]]) || any(abs(row_data[[field]] - rows[[field]][row]) > 1e-12)) {
        stop("Summary row_id does not match the configured row parameters.")
      }
    }
    column <- 0L
    for (type in config$types) {
      panel_abundances <- if (clustered) config$abundances else rows$abundance[row]
      for (abundance in panel_abundances) {
        column <- column + 1L
        panel <- row_data[row_data$type == type & row_data$abundance == abundance, , drop = FALSE]
        heading <- if (row != 1L) "" else if (clustered)
          bquote(pi == .(abundance)) else type_label(type)
        plot(NA_real_, NA_real_, xlim = xrange + c(-padding, padding), ylim = c(-.025, 1.025),
             xlab = "", ylab = if (column == 1L) {
               if (experiment == "inhib") "Rejection rate" else "Power"
             } else "", xaxt = "n", yaxt = "n", main = heading, cex.main = 1.05)
        abline(h = seq(0, 1, .2), col = "grey92")
        abline(v = major_ticks, col = "grey96")
        abline(h = config$alpha, col = "grey55", lty = 3)
        axis(1, at = xvalues, labels = FALSE, tcl = -.2)
        axis(1, at = major_ticks,
             labels = if (clustered) major_ticks / 1000 else format(major_ticks, trim = TRUE),
             cex.axis = .85)
        axis(2, at = seq(0, 1, .2), las = 1, cex.axis = .85)
        if (row == n_rows) mtext(if (clustered) expression(lambda[n]~("×"~10^3)) else
                                  expression(kappa), side = 1, line = 2.2, cex = .95)
        draw_curves(panel)
        box()
      }
    }
    row_label <- if (clustered)
      bquote(sigma == .(rows$sd[row]) * "," ~~ nu == .(rows$k[row])) else
      bquote(lambda[n] == .(rows$lambda_n[row]) * "," ~~ pi == .(rows$abundance[row]))
    mtext(row_label, side = 2, outer = TRUE,
          at = 1 - (row - .5) / n_rows, line = 1.3, cex = 1.05)
  }
  if (clustered) {
    mtext(bquote(alpha == .(config$alpha)), side = 3, outer = TRUE, line = 1.7, cex = .95)
    for (i in seq_along(config$types)) mtext(type_label(config$types[i]),
      side = 3, outer = TRUE, line = .35, at = (i - .5) / length(config$types),
      font = 2, cex = 1.1)
  } else {
    parameters <- if (experiment == "inhib") bquote(eta == 0 * "," ~~ alpha == .(config$alpha)) else
      bquote(eta == .(config$mixed_eta) * "," ~~ sigma == .(config$mixed_sd) * "," ~~
               nu == .(config$mixed_k) * "," ~~ alpha == .(config$alpha))
    mtext(parameters, side = 3, outer = TRUE, line = .45, cex = 1.05)
  }
  legend_height <- min(.14, .7 / par("din")[2L])
  par(fig = c(0, 1, .005, .005 + legend_height), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
  plot.new()
  legend("center", legend = methods[legend_methods], col = colors[legend_methods],
         lty = line_types[legend_methods], pch = point_types[legend_methods],
         lwd = widths[legend_methods], ncol = min(4L, length(legend_methods)), bty = "n", cex = .95,
         x.intersp = .8, y.intersp = 1.1)
  invisible(summary)
}
