# Table S4. Compare four intervals on the same synthetic trials.
# The archive pairs the two saved estimates and halfwidths from strata_comparison.R
# with the GLS and augmented trial-only SEs from strata_intervals.R and
# strata_lasso_intervals.R, evaluated on the same seeded trials.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
simulation <- dirname(dirname(normalizePath(script)))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else file.path(simulation, "results")
draws <- read.csv(file.path(simulation, "reference", "paired_intervals.csv.gz"))

settings <- c("agreement", "one_stratum", "cancellation", "beyond_allowance")
labels <- c("All groups agree", "High differs", "Opposite gaps cancel", "Middle and high differ")
gaps <- c(0, .10, 0, .30)
critical <- qnorm(.975)
truth <- .25

for (setting in settings) {
  ids <- draws$replicate[draws$setting == setting]
  stopifnot(identical(sort(ids), seq_len(1000L)))
}
stopifnot(all(draws$setting %in% settings),
          all(is.finite(as.matrix(draws[c("gls_estimate", "lasso_estimate")]))))
scales <- as.matrix(draws[c("gls_halfwidth", "gls_se", "lasso_halfwidth", "rct_only_se")])
stopifnot(all(is.finite(scales)), all(scales > 0))

interval <- function(estimate, halfwidth) {
  c(coverage = 100 * mean(abs(estimate - truth) <= halfwidth),
    width = 2 * mean(halfwidth))
}

rows <- lapply(seq_along(settings), function(i) {
  x <- draws[draws$setting == settings[i], ]
  calibrated <- interval(x$gls_estimate, x$gls_halfwidth)
  ordinary <- interval(x$gls_estimate, critical * x$gls_se)
  software <- interval(x$lasso_estimate, x$lasso_halfwidth)
  rct <- interval(x$lasso_estimate, critical * x$rct_only_se)
  data.frame(group_differences = labels[i], delta_P = gaps[i],
             calibrated_coverage = calibrated[1], calibrated_width = calibrated[2],
             ordinary_coverage = ordinary[1], ordinary_width = ordinary[2],
             software_coverage = software[1], software_width = software[2],
             rct_only_se_coverage = rct[1], rct_only_se_width = rct[2], row.names = NULL)
})
table <- do.call(rbind, rows)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
format_row <- "%s & %.2f & %.1f & %.3f & %.1f & %.3f & %.1f & %.3f & %.1f & %.3f \\\\"
writeLines(do.call(sprintf, c(list(fmt = format_row), unname(as.list(table)))),
           file.path(out, "table_s4.tex"))
table$delta_P <- sprintf("%.2f", table$delta_P)
for (column in names(table)[-(1:2)]) {
  digits <- if (endsWith(column, "_coverage")) "%.1f" else "%.3f"
  table[[column]] <- sprintf(digits, table[[column]])
}
write.csv(table, file.path(out, "table_s4.csv"), row.names = FALSE)
