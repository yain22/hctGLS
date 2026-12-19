# Reproduce Tables 1, S3 and S4 from archived fits and S4b from its GLS summary.
local({
  # source() records the input filename in its call frame; Rscript uses --file.
  script <- NULL
  for (frame in rev(sys.frames())) {
    if (is.character(frame$ofile) && length(frame$ofile) == 1L) {
      script <- if (isTRUE(frame$chdir)) basename(frame$ofile) else frame$ofile
      break
    }
  }
  if (is.null(script)) {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  }
  root <- dirname(normalizePath(script, mustWork = TRUE))
  simulation <- file.path(root, "replication", "simulation")
  staging <- tempdir()
  rscript <- file.path(R.home("bin"), "Rscript")

  run <- function(script, ...) {
    status <- system2(rscript, shQuote(c("--vanilla", file.path(simulation, script), ...)))
    if (status != 0L) stop("Could not reproduce tables with ", script, call. = FALSE)
  }
  run("recruitment_table.R", file.path(simulation, "reference", "paper_replicates.csv.gz"), staging)
  run(file.path("paired", "paired_table.R"), staging)

  # S4b extends only the two GLS analyses. Keep the 1,000-trial comparison
  # intact and round paired differences only after taking their means.
  d <- read.csv(file.path(simulation, "reference", "strata_50000.csv"))
  s4 <- read.csv(file.path(staging, "table_s4.csv"))
  stopifnot(identical(d$setting, c("agreement", "one_stratum", "cancellation", "beyond_allowance")),
            all(d$n == 50000), all(d$B == .25), identical(d$delta_P, s4$delta_P),
            identical(d$original_fixed, s4$calibrated_coverage))
  two <- function(x) sprintf("%.2f", x)
  three <- function(x) sprintf("%.3f", x)
  s4b <- data.frame(group_differences = s4$group_differences, delta_P = two(d$delta_P),
                    fixed_coverage = two(d$fixed), fixed_mcse = two(d$fixed_mcse),
                    fixed_width = three(d$fixed_width), fixed_se_sd = three(d$fixed_se_sd),
                    trial_coverage = two(d$trial), trial_mcse = two(d$trial_mcse),
                    trial_width = three(d$trial_width), trial_se_sd = three(d$trial_se_sd),
                    difference = two(d$gain), paired_mcse = two(d$gain_mcse))
  write.csv(s4b, file.path(staging, "table_s4b.csv"), row.names = FALSE)
  out <- file.path(root, "results", "tables")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tables <- c("table_1.csv", "table_s3.csv", "table_s4.csv", "table_s4b.csv",
              "paired_widths.csv")
  stopifnot(all(file.copy(file.path(staging, tables), out, overwrite = TRUE)))
  message("Wrote ", paste(tables, collapse = ", "), " in results/tables/.")
})
