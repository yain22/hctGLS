# Reproduce both informative sampling settings in the second simulation study.
# Run from any directory with Rscript design_study.R.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
fits <- file.path(here, "R")
source(file.path(fits, "gls_methods.R"))
source(file.path(fits, "gaussian_calibration.R"))
source(file.path(fits, "aipwr_methods.R"))
source(file.path(fits, "gao_methods.R"))
out <- file.path(here, "results", "informative_sampling")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

settings <- c("S1_external_selection", "S4_shared_selection")
design <- c("External selection", "Shared selection")
methods <- c("Unweighted, full", "Design-weighted, full", "Design-weighted, bounded", "Hybrid AIPW", "Gao ACW")
# Seed offsets match the archived external and shared selection experiments.
seed <- c(42020000L, 42050000L)
pop <- vector("list", 2)
performance <- vector("list", 2)
contrasts <- vector("list", 2)

# Integrate over X1 and the normal residual. The other nine covariates are
# independent of selection, have mean zero and enter the fitted model linearly.
gx <- gauss_rule(160)
gz <- gauss_rule(100, "normal")
x <- rep(gx$x, times = length(gz$x))
e <- rep(gz$x, each = length(gx$x))
w <- as.vector(outer(gx$w/2, gz$w))
z <- cbind(1, x)
y <- 1 + 1.5*x + e
for (k in seq_along(settings)) {
  trial_probability <- .4 + .2*x
  if (k == 1L) {
    external_probability <- plogis(-.3 - .8*x + e)
  } else {
    trial_probability <- trial_probability * plogis(e)
    external_probability <- (.4 - .2*x) * plogis(e)
  }
  wr <- w * trial_probability / sum(w * trial_probability)
  we <- w * external_probability / sum(w * external_probability)
  mu <- sum(wr * y)
  beta <- solve(crossprod(z, we*z), crossprod(z, we*y))
  raw_gap <- sum(colSums(wr*z) * beta) - mu
  weighted_gap <- sum(wr * (1 + 1.5*x)) - mu
  pop[[k]] <- data.frame(setting = design[k], trial_mean = mu,
                         unweighted_gap = raw_gap, design_gap = weighted_gap)

  estimate <- half <- matrix(NA_real_, 1000, length(methods))
  for (j in seq_len(nrow(estimate))) {
    set.seed(seed[k] + j)
    trial <- sample_source(450L, settings[k], "trial")
    trial$A <- sample(rep(0:1, c(150L, 300L)))
    external <- sample_source(1000L, settings[k], "external")
    raw <- moment_stack(trial, external, degree = 1L, design = FALSE)
    weighted <- moment_stack(trial, external, degree = 1L, design = TRUE)
    fit <- rbind(gls_estimate(raw), gls_estimate(weighted), gls_estimate(weighted, B = .5))
    aipw <- fit_aipwr(trial, external)
    acw <- gao_paper_acw(trial, external, study_basis(trial), e = mean(trial$A))
    estimate[j, ] <- c(fit[, "estimate"], aipw[["estimate"]], acw$estimate)
    half[j, ] <- c(fit[, "halfwidth"], aipw[["halfwidth"]], qnorm(.975)*acw$se)
  }
  covers <- abs(estimate) <= half
  performance[[k]] <- data.frame(setting = design[k], method = methods,
    discrepancy = c(raw_gap, weighted_gap, weighted_gap, NA_real_, NA_real_), bias = colMeans(estimate),
    rmse = sqrt(colMeans(estimate^2)), coverage = 100*colMeans(covers),
    mean_width = 2*colMeans(half))
  change <- 100*(as.integer(covers[, 2]) - as.integer(covers[, 1]))
  contrasts[[k]] <- data.frame(setting = design[k], coverage_change = mean(change),
                               paired_mcse = sd(change)/sqrt(length(change)))
}
results <- do.call(rbind, performance)
write.csv(do.call(rbind, pop), file.path(out, "population.csv"), row.names = FALSE)
write.csv(results, file.path(out, "performance.csv"), row.names = FALSE)
write.csv(do.call(rbind, contrasts), file.path(out, "paired_coverage.csv"), row.names = FALSE)
