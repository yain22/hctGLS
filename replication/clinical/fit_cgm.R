# Six-month HbA1c application. Only group statistics are written.
args <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(here, "penalty_methods.R"))
if (length(args) == 1L) {
  cohort <- readRDS(args[1])
} else if (length(args) == 2L) {
  adapter_dir <- file.path(here, "cohort")
  builder <- file.path(adapter_dir, "cohort_6m.R")
  source(builder)
  cohort <- load_cgm_hct_6m_cohorts(adapter_dir, cgm_6m_spec(args[1], args[2]), builder_path = builder)
} else {
  stop("Supply either the local six-month cohort RDS, or the JDRF and T1D Exchange archives.")
}

out <- file.path(here, "results")
dir.create(out, showWarnings = FALSE)
trial <- subset(cohort$trial, model_complete & hba1c0 < 10 & age >= 8 & duration >= 1)
registry <- subset(cohort$registry_indexed, complete_X)
features <- c("hba1c0", "age", "duration", "male", "pump")
stopifnot(nrow(trial) == 440, sum(trial$A) == 228, nrow(registry) == 18571,
          sum(registry$observed_Y) == 273, !anyDuplicated(registry$id))

# Logit response model fitted in the registry frame, including nonrespondents.
x <- cbind(intercept = 1, as.matrix(registry[features]))
response <- as.integer(registry$observed_Y)
observed <- response == 1L
response_fit <- glm.fit(x, response, family = binomial())
pi_hat <- response_fit$fitted.values
stopifnot(response_fit$converged, all(pi_hat > 0 & pi_hat < 1))
x_obs <- x[observed, , drop = FALSE]
y_obs <- registry$Y[observed]
weights <- 1 / pi_hat[observed]

fit_external <- function(response_weighted) {
  w <- if (response_weighted) weights else rep(1, length(y_obs))
  fit <- lm.wfit(x_obs, y_obs, w)
  bread <- crossprod(x_obs, w * x_obs)
  scores <- matrix(0, nrow(x), ncol(x))
  scores[observed, ] <- x_obs * (w * fit$residuals)
  if (response_weighted) {
    # Minus derivative of the weighted outcome score with respect to logit coefficients.
    cross_bread <- crossprod(x_obs, x_obs * (w * fit$residuals * (1 - pi_hat[observed])))
    logit_bread <- crossprod(x, x * (pi_hat * (1 - pi_hat)))
    scores <- scores - (x * (response - pi_hat)) %*% solve(logit_bread, t(cross_bread))
  }
  influence <- scores %*% solve(bread)
  list(coef = fit$coefficients, covariance = crossprod(influence))
}

# Fixed independent arm counts and independent registry patients are the working sampling design.
build_stack <- function(external) {
  h <- as.matrix(trial[features])
  trt <- trial$A == 1L
  by_arm <- function(treated) {
    idx <- trt == treated
    cbind(h[idx, , drop = FALSE], Y = trial$Y[idx])
  }
  treated <- by_arm(TRUE)
  control <- by_arm(FALSE)
  nt <- nrow(treated)
  nc <- nrow(control)
  k <- ncol(treated)
  zmean <- c(1, colMeans(h))
  beta <- external$coef[-1]
  eta <- sum(zmean * external$coef)
  z <- c(colMeans(treated), colMeans(control), external = eta)
  H <- rbind(cbind(diag(k), 0), cbind(diag(k)[, -k, drop = FALSE], 0, diag(k)[, k]),
             c(rep(0, k), 1))
  stack_scores <- function(arm, treated_arm) {
    centered <- sweep(arm, 2, colMeans(arm))
    block <- matrix(0, nrow(arm), length(z))
    columns <- seq_len(k) + if (treated_arm) 0 else k
    block[, columns] <- centered / nrow(arm)
    block[, length(z)] <- drop(centered[, -k, drop = FALSE] %*% beta) / nrow(trial)
    block
  }
  V <- crossprod(stack_scores(treated, TRUE)) + crossprod(stack_scores(control, FALSE))
  V[length(z), length(z)] <- V[length(z), length(z)] + drop(crossprod(zmean, external$covariance %*% zmean))
  f <- c(rep(0, k - 1), 1, -1)
  list(Z = z, H = H, V = V, f = f)
}

affine <- function(stack, bound, trial_only = FALSE) {
  rows <- seq_len(length(stack$Z) - as.integer(trial_only))
  H <- stack$H[rows, , drop = FALSE]
  V <- stack$V[rows, rows, drop = FALSE]
  W <- V
  if (!trial_only) W[nrow(W), ncol(W)] <- W[nrow(W), ncol(W)] + bound^2
  wh <- solve(W, H)
  a <- drop(wh %*% solve(crossprod(H, wh), stack$f))
  stopifnot(max(abs(crossprod(H, a) - stack$f)) < 1e-8)
  se <- sqrt(drop(crossprod(a, V %*% a)))
  a_ext <- if (trial_only) 0 else tail(a, 1)
  bias_se <- bound * abs(a_ext) / se
  critical <- uniroot(function(q) pnorm(q - bias_se) - pnorm(-q - bias_se) - .95,
                      c(0, bias_se + 10), tol = 1e-12)$root
  est <- sum(a * stack$Z[rows])
  data.frame(estimate = est, se = se, lower = est - critical * se, upper = est + critical * se,
             external_coefficient = unname(a_ext), B = bound)
}

weighted_fit <- fit_external(TRUE)
raw_fit <- fit_external(FALSE)
weighted <- build_stack(weighted_fit)
raw <- build_stack(raw_fit)
q <- penalty_reduction(weighted)
raw_q <- penalty_reduction(raw)
trial_fit <- affine(weighted, 0, TRUE)
stopifnot(abs(q$trial - trial_fit$estimate) < 1e-9)
B_grid <- c(.10, .25, .50)
fixed <- do.call(rbind, lapply(B_grid, function(B) affine(weighted, B)))
fixed$method <- "Fixed-B GLS"
affines <- rbind(cbind(affine(weighted, 0, TRUE), method = "Trial-only GLS"),
                 cbind(affine(raw, 0), method = "Raw GLS"),
                 cbind(affine(weighted, 0), method = "Response-weighted full GLS"), fixed)
write.csv(affines, file.path(out, "affine.csv"), row.names = FALSE)
adaptive <- do.call(rbind, lapply(B_grid, function(B) penalty_point_estimates(weighted, B)))
write.csv(adaptive, file.path(out, "adaptive_points.csv"), row.names = FALSE)

fit_stats <- data.frame(summary = c("Response-weighted", "Raw"),
    transported = c(tail(weighted$Z, 1), tail(raw$Z, 1)),
    marginal_se = c(sqrt(tail(diag(weighted$V), 1)), sqrt(tail(diag(raw$V), 1))),
    trial_control = mean(trial$Y[trial$A == 0]),
    adjusted_gap = c(q$D, raw_q$D), s_star = c(q$s, raw_q$s), T = c(q$T, raw_q$T),
    trial_effect = c(q$trial, raw_q$trial),
    full_effect = c(q$tau0, raw_q$tau0), a0b = c(q$a0b, raw_q$a0b))
write.csv(fit_stats, file.path(out, "summaries.csv"), row.names = FALSE)

regs <- do.call(rbind, lapply(c("Response-weighted", "Raw"), function(method) {
  fit <- if (method == "Raw") raw_fit else weighted_fit
  data.frame(summary = method, coefficient = names(fit$coef), estimate = unname(fit$coef),
             se = sqrt(diag(fit$covariance)), row.names = NULL)
}))
write.csv(regs, file.path(out, "external_coefficients.csv"), row.names = FALSE)
write.csv(weighted_fit$covariance, file.path(out, "weighted_coefficient_covariance.csv"))
write.csv(raw_fit$covariance, file.path(out, "raw_coefficient_covariance.csv"))

extern <- registry[observed, , drop = FALSE]
weight_stats <- c(n_trial = nrow(trial), n_treated = sum(trial$A), n_external = nrow(extern),
    frame = nrow(registry), response_rate = mean(response), fitted_pi_min = min(pi_hat),
    fitted_pi_max = max(pi_hat), ess = sum(weights)^2 / sum(weights^2),
    weight_min = min(weights), weight_p25 = unname(quantile(weights, .25)),
    weight_median = median(weights), weight_p75 = unname(quantile(weights, .75)),
    weight_p95 = unname(quantile(weights, .95)), weight_max = max(weights),
    top_decile_share = sum(head(sort(weights, decreasing = TRUE), ceiling(.1*length(weights)))) / sum(weights))
write.csv(data.frame(diagnostic = names(weight_stats), value = unname(weight_stats)),
          file.path(out, "response_weights.csv"), row.names = FALSE)
covars <- do.call(rbind, lapply(features, function(v) {
  ext <- extern[[v]]
  tar <- trial[[v]]
  frame <- registry[[v]]
  data.frame(variable = v, trial_mean = mean(tar), frame_mean = mean(frame), observed_mean = mean(ext),
             weighted_mean = weighted.mean(ext, weights),
             trial_outside_observed_range = sum(tar < min(ext) | tar > max(ext)))
}))
write.csv(covars, file.path(out, "covariates.csv"), row.names = FALSE)
