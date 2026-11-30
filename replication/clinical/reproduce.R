# Run the six-month clinical analysis with the two custodian-supplied ZIP archives.
run_analysis <- function(args) {
  if (length(args) != 2L)
    stop("Supply the trial ZIP and registry ZIP, in that order.")
  archives <- normalizePath(args, winslash = "/", mustWork = TRUE)
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  clinical <- dirname(normalizePath(script, winslash = "/"))
  cache <- tempfile("cohorts-", fileext = ".rds")
  on.exit(if (file.exists(cache)) file.remove(cache))
  run <- function(entry, inputs = character()) {
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", shQuote(file.path(clinical, entry)), vapply(inputs, shQuote, "")))
    if (status != 0L) stop("Clinical analysis stopped in ", entry, call. = FALSE)
  }
  previous <- setwd(dirname(clinical))
  on.exit(setwd(previous), add = TRUE)
  run("cohort/build_cache.R", c(archives, cache))
  for (entry in c("fit_cgm.R", "selection_sensitivity.R", "stratified_trial.R", "subsample_registry.R"))
    run(entry, cache)
  run("full_trial.R", c(cache, file.path(clinical, "results", "full_trial.csv")))
  for (entry in c("calibrate_cgm.R", "calibrate_strata.R", "check_calibration.R", "plot_borrowing.R"))
    run(entry)
}
run_analysis(commandArgs(trailingOnly = TRUE))
