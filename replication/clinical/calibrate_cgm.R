script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
kernel <- file.path(here, "../simulation/R/gaussian_calibration.R")
source(kernel)

folder <- file.path(here, "results")
points <- read.csv(file.path(folder, "adaptive_points.csv"))
bins <- unique(points[c("method", "critical_r_upper", "critical_b_upper")])
eb <- eb_curve(max(bins$critical_b_upper) + 10.01)
groups <- split(bins, list(bins$method, bins$critical_r_upper), drop = TRUE)
critical <- do.call(rbind, lapply(groups, function(g)
  calibrate_rule(g$method[1], g$critical_r_upper[1], g$critical_b_upper, eb)))
j <- match(calibration_key(points), calibration_key(critical))
stopifnot(!anyNA(j))
half <- critical$critical_value[j] * points$sigma0
out <- transform(points, lower = estimate - half, upper = estimate + half,
                 effective_retention = ifelse(T == 0, 1, psi_rule/T),
                 critical_value = critical$critical_value[j], worst_grid_t = critical$worst_grid_t[j])
write.csv(out[c("method", "B", "estimate", "lower", "upper", "effective_retention",
                "critical_value", "worst_grid_t")], file.path(folder, "adaptive_intervals.csv"), row.names = FALSE)
