# Run the six-month clinical analysis with the two custodian-supplied ZIP archives.
run_analysis <- function(args) {
  paper_only <- "--paper-only" %in% args
  args <- args[args != "--paper-only"]
  if (length(args) != 2L)
    stop("Supply the trial ZIP and registry ZIP, in that order.")
  archives <- normalizePath(args, winslash = "/", mustWork = TRUE)
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  clinical <- dirname(normalizePath(script, winslash = "/"))
  cache <- tempfile("cohorts-", fileext = ".rds")
  on.exit(if (file.exists(cache)) file.remove(cache))
  run <- function(entry, inputs = character(), output = "") {
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", shQuote(file.path(clinical, entry)), vapply(inputs, shQuote, "")),
                      stdout = output)
    if (status != 0L) stop("Clinical analysis stopped in ", entry, call. = FALSE)
  }
  previous <- setwd(dirname(clinical))
  on.exit(setwd(previous), add = TRUE)
  run("cohort/build_cache.R", c(archives, cache))
  results <- file.path(clinical, "results")
  dir.create(results, recursive = TRUE, showWarnings = FALSE)
  run("rct_benchmarks.R", c(cache, file.path(results, "rct_benchmarks.csv")))
  run("full_trial.R", c(cache, file.path(results, "full_trial.csv")))
  run("full_trial.R", c("--unit-weights", cache, file.path(results, "full_trial_unweighted.csv")))
  run("clinical_comparators.R", c(cache, file.path(results, "clinical_comparators.csv")))
  run("paper_results.R", c("--refit", results))
  run("clinical_diagnostics.R", c(cache, results))
  run("fit_cgm.R", cache)
  run("check_projections.R", c(cache, results))
  run("figure.R")
  run("full_trial.R", c("--no-upper-limit", archives, file.path(results, "full_trial_no_upper_limit.csv")))
  if (paper_only) return(invisible(NULL))
  for (entry in c("selection_sensitivity.R", "stratified_trial.R", "subsample_registry.R"))
    run(entry, cache)
  run("retained_slopes.R", c(cache, file.path(results, "retained_slopes.csv")))
  run("bootstrap.R", cache, output = file.path(results, "bootstrap.csv"))
  for (entry in c("calibrate_cgm.R", "calibrate_strata.R", "check_calibration.R", "plot_borrowing.R"))
    run(entry)
}
run_analysis(commandArgs(trailingOnly = TRUE))
