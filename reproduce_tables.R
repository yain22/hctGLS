# Reproduce Tables 1 and S3 and the paired width comparison from archived fits.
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

  inputs <- c("--vanilla", file.path(simulation, "recruitment_table.R"),
              file.path(simulation, "reference", "paper_replicates.csv.gz"), staging)
  status <- system2(rscript, shQuote(inputs))
  if (status != 0L) stop("Could not reproduce the simulation tables.", call. = FALSE)
  out <- file.path(root, "results", "tables")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tables <- c("table_1.csv", "table_s3.csv", "paired_widths.csv")
  stopifnot(all(file.copy(file.path(staging, tables), out, overwrite = TRUE)))
  message("Wrote ", paste(tables, collapse = ", "), " in results/tables/.")
})
