# Build the patient-level six-month cache in the temporary directory provided by the runner.
args <- commandArgs(trailingOnly = TRUE)
folder <- file.path("clinical", "cohort")
builder <- file.path(folder, "cohort_6m.R")
source(builder)
spec <- cgm_6m_spec(args[1], args[2])
cohorts <- load_cgm_hct_6m_cohorts(folder, spec, builder_path = builder)
saveRDS(cohorts, args[3])
