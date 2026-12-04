# Refit the AIPW, ACW and adaptive-lasso entries of Table S5.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the cohort RDS and output CSV.")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
simulation <- file.path(dirname(dirname(normalizePath(script))), "simulation")
source(file.path(simulation, "R", "gao_methods.R"))
official <- gao_load_official(file.path(simulation, "..", "..", "inst", "vendor", "SelectiveIntegrative"))

cohort <- readRDS(args[1])
trial <- subset(cohort$trial, model_complete)
external <- subset(cohort$registry_indexed, complete_X & observed_Y)
basis <- c("hba1c0", "age", "duration", "male", "pump")
e <- cohort$spec$trial_assignment_probability
stopifnot(identical(e, 0.5), all(external$A == 0))

aipw <- li_aipw(trial, external, basis, e)
acw <- gao_paper_acw(trial, external, basis, e)
selective <- gao_official(trial, external, official, basis, e)
lasso <- subset(selective, method == "Gao_official_acw.lasso")
stopifnot(nrow(lasso) == 1L)
estimate <- c(aipw[["estimate"]], acw$estimate, lasso$estimate)
se <- c(aipw[["se"]], acw$se, lasso$se)
stopifnot(all(is.finite(estimate)), all(is.finite(se) & se > 0))
z <- qnorm(0.975)
result <- data.frame(method = c("AIPW", "ACW", "Adaptive lasso"), trial_n = nrow(trial),
                     registry_n = nrow(external), estimate, sampling_se = se,
                     lower = estimate - z * se, upper = estimate + z * se,
                     external_controls_used = c(nrow(external), nrow(external),
                                                round(lasso$retained * nrow(external))))
write.csv(result, args[2L], row.names = FALSE)
