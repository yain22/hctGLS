script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))

source(file.path(here, "R/gaussian_calibration.R"))
args <- commandArgs(TRUE)
folder <- if (length(args)) args[1] else "results"
workers <- if (length(args) > 1) as.integer(args[2]) else 1L
started <- proc.time()[["elapsed"]]
bins <- read.csv(file.path(folder, "critical_bins.csv"))
eb <- eb_curve(max(bins$critical_b_upper) + 10.01)
groups <- split(bins, list(bins$method, round(bins$critical_r_upper, 10)), drop = TRUE)
fit <- function(g) calibrate_rule(g$method[1], g$critical_r_upper[1], g$critical_b_upper, eb)
if (workers > 1) {
  cl <- parallel::makeCluster(min(workers, length(groups)))
  rows <- tryCatch({
    parallel::clusterCall(cl, source, file.path(here, "R/gaussian_calibration.R"))
    parallel::clusterExport(cl, "eb")
    parallel::parLapplyLB(cl, groups, fit)
  }, finally = parallel::stopCluster(cl))
} else {
  rows <- lapply(groups, fit)
}
crit <- do.call(rbind, rows)
write.csv(crit, file.path(folder, "critical_values.csv"), row.names = FALSE)
diagnostics <- list(eb_threshold = eb$kink, eb_interpolation_max_checked_error = eb$error,
                    groups = length(groups), bins = nrow(crit), elapsed_seconds = proc.time()[["elapsed"]] - started,
                    t_step = .01, grid_guard = "normal total variation plus deterministic shift",
                    covariance = "treated as known in calibration; estimated in simulation")
jsonlite::write_json(diagnostics, file.path(folder, "calibration_metadata.json"), auto_unbox = TRUE, digits = 15, pretty = TRUE)
