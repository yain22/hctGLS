# Rscript replication/clinical/full_trial.R cohort.rds aggregate_results.csv
# Alternatively provide the trial ZIP, external ZIP, and output CSV.
# Add --unit-weights to obtain unweighted full GLS on the same eligible profiles.
# With both ZIP files, --no-upper-limit rebuilds the registry without the baseline HbA1c cutoff.
args <- commandArgs(trailingOnly = TRUE)
unit_weights <- "--unit-weights" %in% args
no_limit <- "--no-upper-limit" %in% args
args <- args[!args %in% c("--unit-weights", "--no-upper-limit")]
if (length(args) == 2L) {
  if (no_limit) stop("Supply both study ZIP files to rebuild the registry without its HbA1c limit.")
  cohort <- readRDS(args[1L])
} else if (length(args) == 3L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  adapter <- file.path(dirname(normalizePath(script)), "cohort")
  builder <- file.path(adapter, "cohort_6m.R")
  source(builder)
  spec <- cgm_6m_spec(args[1L], args[2L], hba1c_upper = if (no_limit) Inf else 10)
  cohort <- load_cgm_hct_6m_cohorts(adapter, spec, builder_path = builder)
} else stop("Supply a cohort RDS or the two clinical archives, followed by the aggregate output CSV.")

trial <- subset(cohort$trial, model_complete)
external <- subset(cohort$registry_indexed, complete_X)
variables <- c("hba1c0", "age", "duration", "male", "pump")
x <- as.matrix(trial[variables])
z <- cbind(1, as.matrix(external[variables]))
response <- as.logical(external$observed_Y)
zr <- z[response, , drop = FALSE]
w <- rep(1, nrow(zr))
if (!unit_weights) {
  prob <- glm.fit(z, as.numeric(response), family = binomial())$fitted.values
  w <- 1 / prob[response]
}
outcome <- lm.wfit(zr, external$Y[response], w)
beta <- outcome$coefficients[-1L]
gram <- crossprod(zr, zr * w)
score <- matrix(0, nrow(z), ncol(z))
score[response, ] <- zr * (w * outcome$residuals)
if (!unit_weights) {
  info <- crossprod(z, z * (prob * (1 - prob)))
  cross <- crossprod(zr, zr * (w * outcome$residuals * (1 - prob[response])))
  score <- score - (z * (response - prob)) %*% solve(info, t(cross))
}
coefficient_if <- score %*% solve(gram)
hba1c_upper <- cohort$spec$hba1c_upper
# Cohorts built before this field was recorded used a strict upper limit of 10%.
if (is.null(hba1c_upper)) hba1c_upper <- 10
eligible <- with(trial, age >= 8 & duration >= 1 & hba1c0 < hba1c_upper)

clinical_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(clinical_dir, "retained_arm_fit.R"))
full <- retained_arm_fit(trial, x, outcome$coefficients, rep(TRUE, nrow(trial)))
sub <- retained_arm_fit(trial, x, outcome$coefficients, eligible, condition_on_eligible = TRUE)
pooled_gap_if <- retained_arm_fit(trial, x, outcome$coefficients, eligible)$gap_if
external_if <- drop(coefficient_if %*% sub$gamma_gradient)

intervals <- function(name, fit, gap_if, n) {
  var_effect <- sum(fit$effect_if^2)
  var_gap <- sum(gap_if^2) + sum(external_if^2)
  joint <- sum(fit$effect_if * gap_if)
  bound <- if (unit_weights) 0 else c(Inf, 0, 0.25, 0.5)
  a <- -joint / (var_gap + bound^2)
  estimate <- fit$estimate + a * sub$gap
  se <- sqrt(var_effect + 2 * a * joint + a^2 * var_gap)
  shift <- numeric(length(bound))
  finite <- is.finite(bound)
  shift[finite] <- abs(a[finite]) * bound[finite] / se[finite]
  critical <- vapply(shift, function(u) uniroot(
    function(t) pnorm(t-u) - pnorm(-t-u) - .95, c(0,u+8), tol=1e-12)$root, numeric(1))
  data.frame(target = name, trial_n = n, borrowing_n = sum(eligible), B = bound,
             gap = sub$gap, gap_se = sqrt(var_gap), covariance = joint,
             coefficient = a, estimate = estimate, sampling_se = se,
             lower = estimate - critical * se, upper = estimate + critical * se,
             registry_responders = sum(response))
}
result <- rbind(intervals("Complete trial", full, pooled_gap_if, nrow(trial)),
                intervals("Shared eligibility", sub, sub$gap_if, sum(eligible)))
write.csv(result, tail(args, 1L), row.names = FALSE)
