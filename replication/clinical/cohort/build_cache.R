# Build the patient-level six-month cache in the temporary directory provided by the runner.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4)
  stop("Supply the trial ZIP, registry ZIP, output RDS and optionally the upper HbA1c limit.")
folder <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])))
builder <- file.path(folder, "cohort_6m.R")
source(builder)
upper <- if (length(args) == 4L) as.numeric(args[4L]) else 10
spec <- cgm_6m_spec(args[1], args[2], hba1c_upper = upper)
cohorts <- load_cgm_hct_6m_cohorts(folder, spec, builder_path = builder)
saveRDS(cohorts, args[3])
