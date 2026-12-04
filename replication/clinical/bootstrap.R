# Optional diagnostic only. The paper used analytic plug-in variance for Design-weighted Borrowing GLS.
# From the project root: Rscript replication/clinical/bootstrap.R cohort.rds [replicates]
# The CSV on standard output contains the original estimates and patient-bootstrap intervals.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L)
  stop("Supply the derived six-month cohort RDS and, optionally, a replicate count.")
B <- if (length(args) == 2L) as.numeric(args[2]) else 3000L
if (!is.finite(B) || B < 2 || B != floor(B) || B > .Machine$integer.max - 824700)
  stop("The replicate count must be a whole number of at least two within the seed range.")

cohort <- readRDS(args[1])
trial <- subset(cohort$trial, model_complete & age >= 8 & duration >= 1 & hba1c0 < 10)
registry <- subset(cohort$registry_indexed, complete_X)
features <- c("hba1c0", "age", "duration", "male", "pump")
registry_x <- cbind(1, as.matrix(registry[features]))
measured <- as.logical(registry$observed_Y)
registry_y <- registry$Y[measured]
linear_x <- registry_x[measured, , drop = FALSE]
quadratic_x <- cbind(linear_x, (registry$hba1c0[measured] - 7.5)^2)
trial_x <- as.matrix(trial[features])
trial_xy <- cbind(trial_x, Y = trial$Y)
trial_curve <- (trial$hba1c0 - 7.5)^2
treated <- which(trial$A == 1L)
control <- which(trial$A == 0L)
stopifnot(length(treated) + length(control) == nrow(trial), !anyDuplicated(trial$id),
          !anyDuplicated(registry$id), !anyNA(measured), all(is.finite(registry_y)))

# Patient multiplicities represent sampling with replacement. The registry includes nonresponders.
sample_counts <- function(n) tabulate(sample.int(n, replace = TRUE), nbins = n)
estimate <- function(draw) {
  registry_count <- rep(1, nrow(registry))
  trial_count <- rep(1, nrow(trial))
  if (draw > 0L) {
    set.seed(824700L + draw)
    registry_count <- sample_counts(nrow(registry))
    trial_count[control] <- sample_counts(length(control))
    trial_count[treated] <- sample_counts(length(treated))
  }
  response <- glm.fit(registry_x, as.integer(measured), weights = registry_count,
                      family = quasibinomial())
  p <- response$fitted.values[measured]
  if (!response$converged || response$rank < ncol(registry_x) || any(!is.finite(p) | p <= 0 | p >= 1))
    stop("The response model did not give an identifiable fit with positive response weights.")
  raw_weight <- registry_count[measured]
  weighted <- raw_weight / p
  raw_coef <- lm.wfit(linear_x, registry_y, raw_weight)$coefficients
  linear_coef <- lm.wfit(linear_x, registry_y, weighted)$coefficients
  quadratic_coef <- lm.wfit(quadratic_x, registry_y, weighted)$coefficients
  trial_average <- c(1, drop(crossprod(trial_x, trial_count)) / nrow(trial))
  prediction <- sum(trial_average * linear_coef)
  raw_prediction <- sum(trial_average * raw_coef)
  quadratic_average <- c(trial_average, weighted.mean(trial_curve, trial_count))
  quadratic_prediction <- sum(quadratic_average * quadratic_coef)

  # Refit both residualization slopes using the arm-specific means and their covariance.
  arm_moments <- function(rows) {
    n <- length(rows)
    values <- trial_xy[rows, , drop = FALSE]
    counts <- trial_count[rows]
    means <- drop(crossprod(values, counts)) / n
    centered <- sweep(values, 2L, means)
    list(mean = means, covariance = crossprod(centered, counts * centered) / n^2)
  }
  t <- arm_moments(treated)
  c0 <- arm_moments(control)
  cov_difference <- t$covariance + c0$covariance
  x <- seq_along(features)
  y <- ncol(trial_xy)
  imbalance <- t$mean[x] - c0$mean[x]
  slope_trial <- solve(cov_difference[x, x], cov_difference[x, y])
  f <- length(treated) / nrow(trial)
  cov_pooled <- f * t$covariance[x, x] - (1 - f) * c0$covariance[x, x]
  slope_gap <- solve(cov_difference[x, x], cov_pooled %*% linear_coef[-1] + c0$covariance[x, y])
  trial_effect <- t$mean[y] - c0$mean[y] - sum(imbalance * slope_trial)
  gap <- prediction - c0$mean[y] - sum(imbalance * slope_gap)
  result <- c(prediction, prediction - raw_prediction, quadratic_prediction - prediction,
              trial_effect, gap)
  if (any(!is.finite(result))) stop("The fitted regressions did not give finite estimates.")
  unname(result)
}

point <- estimate(0L)
draws <- vapply(seq_len(B), function(i)
  tryCatch(estimate(i), error = function(e)
    stop("Bootstrap replicate ", i, " failed: ", conditionMessage(e), call. = FALSE)), point)
limits <- t(apply(draws, 1L, quantile, probs = c(.025, .975), names = FALSE))
targets <- c("Response-weighted registry prediction", "Weighted minus raw prediction",
             "Added curvature minus original prediction", "Retained-arm treatment contrast",
             "Adjusted external discrepancy")
write.csv(data.frame(target = targets, estimate = point, bootstrap_se = apply(draws, 1L, sd),
                     lower_95 = limits[, 1L], upper_95 = limits[, 2L]), row.names = FALSE)

# Binomial order statistics give the Monte Carlo uncertainty of the conditional bootstrap quantile.
ranks <- qbinom(c(.025, .975), B, .025) + c(0L, 1L)
if (all(ranks >= 1 & ranks <= B)) {
  endpoints <- sort(draws[5L, ])[ranks]
  message(sprintf(paste0("Adjusted discrepancy: 95%% Monte Carlo interval for its bootstrap ",
                         "2.5th percentile [%.6f, %.6f] (ordered draws %d and %d of %d)."),
                  endpoints[1L], endpoints[2L], ranks[1L], ranks[2L], B))
}
