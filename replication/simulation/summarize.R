# Rscript summarize.R [replicate file] [output directory]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
root <- dirname(normalizePath(script))
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else file.path(root, "reference", "replicates.csv.gz")
out <- if (length(args) >= 2L) args[2] else "results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "R", "report.R"))
summarize_results(read.csv(input), out)
