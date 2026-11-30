# Run fit_cgm.R first. Inputs use the same cohort RDS or the two study archives.
args <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
if (length(args) == 1) {
  cohort <- readRDS(args[1])
} else if (length(args) == 2) {
  adapter <- file.path(here, "cohort")
  builder <- file.path(adapter, "cohort_6m.R")
  source(builder)
  cohort <- load_cgm_hct_6m_cohorts(adapter, cgm_6m_spec(args[1], args[2]), builder_path = builder)
} else {
  stop("Supply a local cohort RDS, or the JDRF and T1D Exchange archives.")
}

out <- file.path(here, "results")
source(file.path(here, "cohort", "randomized_trial_frame.R"))
randomized <- randomized_trial_frame(cohort)
eligible <- with(randomized, age >= 8 & duration >= 1 & hba1c0 < 10)
retention <- do.call(rbind, lapply(c(1L, 0L), function(a) {
  assigned <- randomized$A == a
  known_eligible <- assigned & !is.na(eligible) & eligible
  kept <- sum(known_eligible & randomized$model_complete)
  data.frame(arm = if (a == 1L) "CGM" else "Concurrent control", randomized = sum(assigned),
             eligible = sum(known_eligible), known_ineligible = sum(assigned & !is.na(eligible) & !eligible),
             eligibility_unclassified = sum(assigned & is.na(eligible)), retained = kept,
             fraction_retained_among_known_eligible = kept / sum(known_eligible))
}))
write.csv(retention, file.path(out, "arm_retention.csv"), row.names = FALSE)

trial <- randomized[which(eligible & randomized$model_complete), ]
frame <- subset(cohort$registry_indexed, complete_X)
responders <- subset(frame, observed_Y)
formula <- ~ hba1c0 + age + duration + male + pump
z <- model.matrix(formula, frame)
z_trial <- model.matrix(formula, trial)
# E[Y|z,L=0] = E[Y|z,L=1] + delta. Project the change in the full-frame
# mean onto the same basis, anchoring delta=0 at the original weighted fit.
missing_projection <- drop(qr.solve(z, as.numeric(!frame$observed_Y)))
response_model <- glm.fit(z, as.integer(frame$observed_Y), family = binomial())
from_model <- drop(qr.solve(z, 1 - response_model$fitted.values))
stopifnot(max(abs(missing_projection - from_model)) < 1e-8)
trial_loading <- sum(colMeans(z_trial) * missing_projection)
base <- subset(read.csv(file.path(out, "summaries.csv")), summary == "Response-weighted")
affine <- subset(read.csv(file.path(out, "affine.csv")), method != "Raw GLS")
shifted <- do.call(rbind, lapply(c(-.25, 0, .25), function(delta) {
  change <- delta * trial_loading
  data.frame(missing_minus_observed = delta, trial_loading = trial_loading,
             transported = base$transported + change, adjusted_gap = base$adjusted_gap + change,
             method = affine$method, borrowing_B = affine$B,
             contrast_at_baseline_weights = affine$estimate + affine$external_coefficient * change)
}))
write.csv(shifted, file.path(out, "nonresponse_shift.csv"), row.names = FALSE)

# A trial baseline vector is in the observed external convex hull exactly
# when it has nonnegative external weights reproducing its covariates and
# summing to one. Binary covariates must match at both their coordinates.
continuous <- c("hba1c0", "age", "duration")
outside <- logical(nrow(trial))
for (sex in 0:1) for (pump_use in 0:1) {
  pool <- responders[responders$male == sex & responders$pump == pump_use, ]
  members <- which(trial$male == sex & trial$pump == pump_use)
  vertices <- scale(as.matrix(pool[continuous]))
  targets <- scale(as.matrix(trial[members, continuous]), center = attr(vertices, "scaled:center"),
                   scale = attr(vertices, "scaled:scale"))
  constraints <- rbind(1, t(vertices))
  for (i in seq_along(members)) {
    fit <- lpSolve::lp("min", rep(0, nrow(vertices)), constraints,
                       rep("=", nrow(constraints)), c(1, targets[i, ]))
    stopifnot(fit$status %in% c(0L, 2L))
    outside[members[i]] <- fit$status == 2L
  }
}
marginal_outside <- Reduce(`|`, lapply(continuous, function(v) {
  limits <- range(responders[[v]])
  trial[[v]] < limits[1] | trial[[v]] > limits[2]
}))
covariates <- c(continuous, "male", "pump")
external_matrix <- scale(as.matrix(responders[covariates]))
trial_matrix <- scale(as.matrix(trial[covariates]), center = attr(external_matrix, "scaled:center"),
                      scale = attr(external_matrix, "scaled:scale"))
constraints <- rbind(1, t(external_matrix))
support <- do.call(rbind, lapply(c("All", "CGM", "Concurrent control"), function(group) {
  keep <- if (group == "All") rep(TRUE, nrow(trial)) else trial$A == (group == "CGM")
  # A pooled indicator mean is a proportion. All 273 responders, across
  # sex and pump-use strata, can contribute to representing this vector.
  target <- c(1, colMeans(trial_matrix[keep, , drop = FALSE]))
  hull <- lpSolve::lp("min", rep(0, ncol(constraints)), constraints,
                      rep("=", nrow(constraints)), target)
  stopifnot(hull$status %in% c(0L, 2L))
  if (hull$status == 0L) {
    stopifnot(min(hull$solution) >= -1e-8,
              max(abs(constraints %*% hull$solution-target)) < 1e-7)
  }
  data.frame(group = group, profiles = sum(keep), outside_any_continuous_marginal = sum(keep & marginal_outside),
             outside_joint_hull = sum(keep & outside),
             outside_joint_hull_but_in_marginal_ranges = sum(keep & outside & !marginal_outside),
             group_mean_in_joint_hull = hull$status == 0L)
}))
write.csv(support, file.path(out, "joint_support.csv"), row.names = FALSE)
