# Rscript finalize.R [output directory]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
root <- dirname(normalizePath(script))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "results"
source(file.path(root, "R", "report.R"))
complete_intervals(read.csv(file.path(out, "fits.csv")),
                   read.csv(file.path(out, "critical_values.csv")), out)
summarize_results(read.csv(file.path(out, "replicates.csv")), out)
