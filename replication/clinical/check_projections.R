# Compare the joint influence calculations with numerical perturbations of both samples.
# Usage: Rscript check_projections.R cohort.rds temporary_results_directory
args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "projection_diagnostics.R"))
perturb <- function(t, g, h) {
  rcase <- exp(t*g)
  tcase <- exp(t*h)
  prop <- glm.fit(z, as.numeric(obs), weights = rcase, family = quasibinomial())$fitted.values
  tcase <- tcase / ave(tcase, trial$A, FUN = mean)
  standardized <- function(basis, trial_basis, weight) {
    coeff <- lm.wfit(basis[obs,,drop=FALSE], y, rcase[obs]*weight)$coefficients
    sum(tcase * drop(trial_basis %*% coeff)) / length(tcase)
  }
  c(standardized(z,zt,1),standardized(z,zt,1/prop[obs]),
    standardized(expanded,expanded_trial,1/prop[obs]))
}
set.seed(17481)
err <- numeric(12)
for (i in seq_along(err)) {
  g <- rnorm(nrow(registry))
  h <- rnorm(nrow(trial))
  analytic <- vapply(fits, function(f) sum(f$IF * c(g,h)), numeric(1))
  step <- 2e-5
  finite <- (perturb(step,g,h) - perturb(-step,g,h))/(2*step)
  err[i] <- max(abs(analytic - finite))
}
stopifnot(max(err) < 1e-6)
cat("Checked 36 directional derivatives; maximum absolute error", max(err), "\n")
