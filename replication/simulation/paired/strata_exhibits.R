# Write the paired performance summary and the supplementary interval comparison.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
source(file.path(here, "strata_tap.R"))
args <- commandArgs(trailingOnly = TRUE)
results <- if (length(args)) args[1L] else file.path(here, "strata_results")
source_dir <- results
setting <- c("agreement", "one_stratum", "cancellation", "beyond_allowance")
labels <- c("All groups agree", "High differs", "Opposite gaps cancel", "Middle and high differ")
delta <- c(0, .10, 0, .30)
metrics <- read.csv(file.path(results, "strata_summary.csv"))
gls <- subset(metrics, method == "fixed_GLS")
lasso <- subset(metrics, method == "acw.lasso")
paired <- read.csv(file.path(results, "strata_paired.csv"))
intervals <- read.csv(file.path(results, "strata_interval_calibration.csv"))

gls <- gls[match(setting, gls$setting), ]
lasso <- lasso[match(setting, lasso$setting), ]
paired <- paired[match(setting, paired$setting), ]
intervals <- intervals[match(setting, intervals$setting), ]
stopifnot(identical(gls$setting, setting), identical(lasso$setting, setting),
          identical(paired$setting, setting), identical(intervals$setting, setting),
          all(gls$complete == lasso$complete), all(gls$complete == intervals$n),
          max(abs(gls$coverage - lasso$coverage - paired$coverage)) < 1e-8,
          max(abs(gls$coverage - intervals$calibrated_coverage)) < 1e-8)
rows <- sprintf("%s & %.2f & %.1f & %.1f & %.1f & %.3f & %.3f & %.3f & %.3f \\\\",
                labels, delta, gls$coverage, lasso$coverage, paired$coverage,
                gls$width, lasso$width, gls$rmse, lasso$rmse)
writeLines(rows, file.path(source_dir, "paired_results.tex"))

scale_check <- read.csv(file.path(results, "strata_lasso_intervals.csv"))
scale_check <- scale_check[match(setting, scale_check$setting), ]
stopifnot(identical(scale_check$setting, setting), all(intervals$n == scale_check$n),
          max(abs(scale_check$lasso_coverage - lasso$coverage)) < 1e-8,
          max(abs(scale_check$lasso_mean_width - lasso$width)) < 1e-8)
stopifnot(max(abs(intervals$tap_coverage - subset(metrics,method=="test_and_pool")$coverage[
    match(setting,subset(metrics,method=="test_and_pool")$setting)])) < 1e-8)
intervals$software_coverage <- scale_check$lasso_coverage
intervals$software_width <- scale_check$lasso_mean_width
intervals$rct_only_se_coverage <- scale_check$aipw_se_coverage
intervals$rct_only_se_width <- scale_check$aipw_se_mean_width
rows <- paired_table_rows(intervals)
writeLines(rows, file.path(source_dir, "paired_diagnostics.tex"))
