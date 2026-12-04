# Numerical examples in Table S2 and Figures S1-S5. Run in base R.
patients <- data.frame(
  patient = sprintf("P%02d", 1:6),
  R = c(1, 1, 1, 1, 0, 0), A = c(1, 1, 0, 0, 0, 0),
  X1 = c(.20, .70, .30, .80, .25, .65), X2 = c(0, 1, 1, 0, 0, 1),
  Y = c(8.4, 10.1, 7.2, 8.5, 6.9, 8.0), d = c(NA, NA, NA, NA, 2, 1)
)
cat("Table S2 and Figures S1-S2\n")
print(patients, row.names = FALSE)
trial <- subset(patients, R == 1)
external <- subset(patients, R == 0)
print(c(trial_X2 = mean(trial$X2), external_X2 = mean(external$X2),
        weighted_external_X2 = weighted.mean(external$X2, external$d)))
control_mean <- mean(trial$Y[trial$A == 0])
prediction <- weighted.mean(external$Y, external$d)
print(c(control_mean = control_mean, raw_external = mean(external$Y),
        weighted_external = prediction, gap = prediction - control_mean))
print(colMeans(model.matrix(~ X1 + X2, trial)))

# Figure S3. Outcomes 4 and 6 are equally frequent in the eligible population.
outcome <- c(4, 6)
entry <- c(.10, .30)
share <- entry / sum(entry)
prediction <- mean(outcome)
trial_mean <- sum(share * outcome)
cat("\nFigure S3. Recruitment and prediction bias\n")
print(data.frame(outcome, entry, trial_share = share))
print(c(prediction = prediction, trial_mean = trial_mean, bias = prediction - trial_mean,
        entry_probability = mean(entry),
        entry_residual_covariance = mean((entry - mean(entry)) * (outcome - prediction))))

# Figure S4. The endpoints enclose standard normal mass for signed bias v.
coverage <- function(critical, v) pnorm(critical - v) - pnorm(-critical - v)
critical_95 <- function(u) {
  uniroot(function(critical) coverage(critical, u) - .95,
          c(0, u + 8), tol = 1e-12)$root
}
critical <- critical_95(1)
v <- c(0, 1, -1)
cat("\nFigure S4. Coverage with standardized bias allowance 1\n")
print(data.frame(v, critical, lower = -critical - v, upper = critical - v,
                 coverage_percent = 100 * coverage(critical, v)))

# Figure S5 and Algorithm S1. The three sample means are independent.
treated <- 7
control <- 5
external <- 6
var_treated <- .20^2
var_control <- .20^2
var_external <- .10^2
B <- c(0, .20)
weight <- var_control / (var_control + var_external + B^2)
control_mean <- control + weight * (external - control)
effect <- treated - control_mean
se <- sqrt(var_treated + (1 - weight)^2 * var_control + weight^2 * var_external)
bias_bound <- weight * B
u <- bias_bound / se
critical <- vapply(u, critical_95, numeric(1))
cat("\nFigure S5. Borrowing and the treatment contrast\n")
print(data.frame(B, weight, retained = weight / weight[1L], control_mean, effect, se,
                 bias_bound, u, critical, lower = effect - critical * se,
                 upper = effect + critical * se), row.names = FALSE)
ratio <- 0:2
print(data.frame(sd_over_gap_se = ratio, retained_percent = 100 / (1 + ratio^2)),
      row.names = FALSE)
