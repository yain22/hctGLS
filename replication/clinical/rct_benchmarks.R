# Rscript replication/clinical/rct_benchmarks.R trial.zip rct_benchmarks.csv
# A cohort RDS from the clinical import can replace the trial archive.
# Only aggregate estimates from randomized participants are written.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply a trial archive or cohort RDS and an output CSV.")

if (tolower(tools::file_ext(args[1])) == "rds") {
  trial <- readRDS(args[1])$trial
} else {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  adapter <- file.path(dirname(normalizePath(script)), "cohort")
  source(file.path(adapter, "cohort_6m.R"))
  source(file.path(adapter, "cohort_trial_adapter.R"))
  extracted <- tempfile("trial_benchmarks_")
  dir.create(extracted)
  raw <- tryCatch({
    files <- cgm_6m_extract(args[1], "(tblAPtSummary|tblALabHbA1c)\\.csv$", extracted)
    cgm_read_trial_tables(dirname(files[grepl("tblAPtSummary\\.csv$", files)]))$cohort
  }, finally = unlink(extracted, recursive = TRUE))
  trial <- cgm_6m_format(raw, "Trial", 0.5)
}
trial <- subset(trial, model_complete)

fit_trial <- function(formula, method) {
  fit <- lm(formula, data = trial)
  X <- model.matrix(fit)
  arm_weight <- drop(X %*% solve(crossprod(X))[, "A"])
  estimate <- unname(coef(fit)["A"])
  se <- sqrt(sum((arm_weight * residuals(fit))^2 / (1 - hatvalues(fit))))
  halfwidth <- qnorm(.975) * se
  data.frame(trial_n = nrow(X), method = method, estimate = estimate, se = se,
             lower = estimate - halfwidth, upper = estimate + halfwidth)
}
result <- rbind(
  fit_trial(Y ~ A, "ANOVA"),
  fit_trial(Y ~ A + hba1c0 + age + duration + male + pump, "ANCOVA")
)
write.csv(result, args[2], row.names = FALSE)
