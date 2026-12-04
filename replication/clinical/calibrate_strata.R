script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
kernel <- file.path(here, "../simulation/R/gaussian_calibration.R")
source(kernel)

folder <- file.path(here, "results")
d <- read.csv(file.path(folder, "stratified_gls.csv"))
critical <- vapply(seq_len(nrow(d)), function(j)
  calibrate_rule("design_REML_95", d$critical_r_upper[j], d$critical_b_upper[j])$critical_value, numeric(1))
out <- transform(d, threshold_lo = thresholded - critical*sigma0, threshold_hi = thresholded + critical*sigma0,
                 critical = critical)
write.csv(out, file.path(folder, "stratified_intervals.csv"), row.names = FALSE)
