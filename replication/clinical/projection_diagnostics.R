# Reproduce the expanded clinical projection analyses from the six-month cohort.
# Supply either the derived six-month cohort or the two source archives.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 2L) {
  cohort <- readRDS(args[1])
} else if (length(args) == 3L) {
  here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
  adapter <- file.path(here, "cohort")
  builder <- file.path(adapter, "cohort_6m.R")
  source(builder)
  cohort <- load_cgm_hct_6m_cohorts(adapter, cgm_6m_spec(args[1], args[2]), builder_path = builder)
} else {
  stop("Supply a cohort RDS and output directory, or trial ZIP, registry ZIP and output directory.")
}
out <- tail(args, 1)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
trial <- subset(cohort$trial, model_complete & hba1c0 < 10 & age >= 8 & duration >= 1)
registry <- subset(cohort$registry_indexed, complete_X)
features <- c("hba1c0", "age", "duration", "male", "pump")
z <- cbind(1, as.matrix(registry[features]))
zt <- cbind(1, as.matrix(trial[features]))
obs <- as.logical(registry$observed_Y)
y <- registry$Y[obs]
stopifnot(nrow(trial) == 440, sum(trial$A) == 228, nrow(z) == 18571, sum(obs) == 273)
pi <- glm.fit(z, as.numeric(obs), family = binomial())$fitted.values
logit_score <- z * (obs - pi)
logit_info <- crossprod(z, z * (pi * (1 - pi)))

project <- function(basis, trial_basis, weighted) {
  basis_obs <- basis[obs, , drop = FALSE]
  w <- if (weighted) 1 / pi[obs] else rep(1, sum(obs))
  coeff <- lm.wfit(basis_obs, y, w)$coefficients
  residual <- y - drop(basis_obs %*% coeff)
  gram <- crossprod(basis_obs, w * basis_obs)
  target <- colMeans(trial_basis)
  direction <- solve(gram, target)
  record_weights <- w * drop(basis_obs %*% direction)
  registry_if <- numeric(nrow(z))
  registry_if[obs] <- record_weights * residual
  if (weighted) {
    cross <- colSums(z[obs, , drop = FALSE] * (record_weights * residual * (1 - pi[obs])))
    registry_if <- registry_if - drop(logit_score %*% solve(logit_info, cross))
  }
  pred <- drop(trial_basis %*% coeff)
  trial_if <- (pred - ave(pred, trial$A, FUN = mean)) / length(pred)
  stopifnot(max(abs(drop(crossprod(record_weights, basis_obs)) - target)) < 1e-8)
  list(mean = sum(target * coeff), IF = c(registry_if, trial_if), w = record_weights, beta = coeff)
}

expanded <- cbind(z, curvature = (registry$hba1c0 - 7.5)^2)
expanded_trial <- cbind(zt, curvature = (trial$hba1c0 - 7.5)^2)
raw <- project(z, zt, FALSE)
base <- project(z, zt, TRUE)
rich <- project(expanded, expanded_trial, TRUE)
fits <- list(raw = raw, response_weighted = base, response_weighted_quadratic = rich)
rows <- do.call(rbind, lapply(names(fits), function(id) {
  f <- fits[[id]]
  data.frame(fit = id, prediction = f$mean, se = sqrt(sum(f$IF^2)),
             effective_records = 1 / sum(f$w^2), negative_n = sum(f$w < 0),
             negative_mass = -sum(pmin(f$w, 0)), max_abs_weight = max(abs(f$w)))
}))
compare <- function(label, a, b) {
  se <- sqrt(sum((a$IF - b$IF)^2))
  change <- a$mean - b$mean
  data.frame(contrast = label, change = change, se = se,
             lower = change - qnorm(.975)*se, upper = change + qnorm(.975)*se)
}
changes <- rbind(compare("Weighted minus raw, original basis", base, raw),
                 compare("Quadratic minus original, weighted", rich, base))

# Finite-frame sensitivity to a bounded mean shift among missing outcomes.
# Each coefficient is the change in the standardized projection produced by
# a one-unit perturbation of one missing record's conditional mean.
frame_weights <- drop(z %*% solve(crossprod(z), colMeans(zt)))
a <- frame_weights[!obs]
sensitivity <- data.frame(constant_shift_multiplier = sum(a),
                          arbitrary_shift_multiplier = sum(abs(a)),
                          negative_n = sum(a < 0), negative_mass = -sum(pmin(a, 0)))

# Weighted residualization recovers the exact change induced by the extra term.
u <- expanded[, ncol(expanded)]
u_reg <- lm.wfit(z[obs, , drop = FALSE], u[obs], 1/pi[obs])$coefficients
trial_u <- mean(expanded_trial[, ncol(expanded_trial)] - drop(zt %*% u_reg))
outcome_slope <- unname(tail(rich$beta, 1))
stopifnot(abs(trial_u * outcome_slope - (rich$mean - base$mean)) < 1e-9,
          abs(sum(a) - .98568) < 1e-5,
          abs(rich$mean - sum(rich$w * y)) < 1e-9)
bridge <- data.frame(residualized_trial_mean = trial_u, outcome_slope = outcome_slope,
                     signed_increment = trial_u * outcome_slope)
write.csv(rows, file.path(out, "projections.csv"), row.names = FALSE)
write.csv(changes, file.path(out, "paired_changes.csv"), row.names = FALSE)
write.csv(bridge, file.path(out, "curvature_decomposition.csv"), row.names = FALSE)
write.csv(sensitivity, file.path(out, "missing_outcome_envelope.csv"), row.names = FALSE)
