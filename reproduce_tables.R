# Reproduce Tables 1, S3 and S4 from the archived simulation replicates.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
root <- dirname(normalizePath(script))
simulation <- file.path(root, "replication", "simulation")
staging <- tempdir()
rscript <- file.path(R.home("bin"), "Rscript")

run <- function(script, ...) {
  status <- system2(rscript, shQuote(c("--vanilla", file.path(simulation, script), ...)))
  if (status != 0L) stop("Could not reproduce tables with ", script, call. = FALSE)
}
run("recruitment_table.R", file.path(simulation, "reference", "replicates.csv.gz"), staging)
run(file.path("paired", "paired_table.R"), staging)

out <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tables <- c("table_1.csv", "table_s3.csv", "table_s4.csv")
stopifnot(all(file.copy(file.path(staging, tables), out, overwrite = TRUE)))
message("Wrote ", paste(tables, collapse = ", "), " in results/tables/.")
