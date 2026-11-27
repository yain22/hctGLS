# Rscript run_simulation.R [replicates] [workers] [output directory]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
root <- dirname(normalizePath(script))
args <- commandArgs(trailingOnly = TRUE)
n <- if (length(args)) as.integer(args[1]) else 1000L
workers <- if (length(args) >= 2L) as.integer(args[2]) else 1L
out <- if (length(args) >= 3L) args[3] else "results"
stopifnot(!is.na(n), n >= 2L, n < 100000L, !is.na(workers), workers >= 1L)
needed <- c("MASS", "glmnet", "nleqslv", "caret")
missing <- needed[!vapply(needed, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) stop("Install these R packages first: ", paste(missing, collapse = ", "))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

source(file.path(root, "R", "study.R"))
chunks <- split(seq_len(n), ceiling(seq_len(n) / 20))
jobs <- list()
for (s in seq_along(scenarios))
  for (ids in chunks) jobs[[length(jobs) + 1L]] <- list(scenario = s, ids = ids)
if (workers == 1L) {
  official <- load_simulation(root)
  fitted <- lapply(jobs, simulate_scenario)
} else {
  cl <- parallel::makeCluster(min(workers, length(jobs)))
  fitted <- tryCatch({
    parallel::clusterExport(cl, c("root", "load_simulation"))
    parallel::clusterEvalQ(cl, { official <- load_simulation(root); NULL })
    parallel::parLapplyLB(cl, jobs, simulate_scenario)
  }, finally = parallel::stopCluster(cl))
}
fits <- do.call(rbind, fitted)
fits <- fits[order(fits$scenario, fits$degree, fits$rep, fits$method), ]
bins <- c("method", "critical_r_upper", "critical_b_upper")
adaptive <- is.finite(fits$sigma0)
write.csv(unique(fits[adaptive, bins]), file.path(out, "critical_bins.csv"), row.names = FALSE)
write.csv(fits, file.path(out, "fits.csv"), row.names = FALSE)
source(file.path(root, "R", "report.R"))
cache <- file.path(root, "reference", "critical_values.csv")
complete_intervals(fits, read.csv(cache), out)
summarize_results(read.csv(file.path(out, "replicates.csv")), out)
message(n, " paired replicates per setting. Results written to ", out)
