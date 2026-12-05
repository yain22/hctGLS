# Compare standard errors at the same selective-borrowing estimate in each simulated trial.
# Run Rscript strata_lasso_intervals.R, optionally followed by a results directory.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else file.path(here, "strata_results")
source(file.path(here, "strata_samples.R"))
con <- gzfile(file.path(out, "strata_draws.csv.gz"), "rt")
lasso <- subset(read.csv(con), method == "acw.lasso")
close(con)

# Fit each randomized arm using all ten covariates and the quadratic stratum term.
# The package divides the second central moment of the AIPW scores by trial size.
trial_aipw <- function(trial) {
  arm <- trial$A
  y <- trial$Y
  h <- cbind(1, as.matrix(trial[, c(paste0("X", 1:10), "X1_sq")]))
  m0 <- drop(h %*% lm.fit(h[arm == 0, , drop = FALSE], y[arm == 0])$coefficients)
  m1 <- drop(h %*% lm.fit(h[arm == 1, , drop = FALSE], y[arm == 1])$coefficients)
  p <- mean(arm)
  score <- m1 - m0 + arm*(y - m1)/p - (1-arm)*(y - m0)/(1-p)
  center <- mean(score)
  c(estimate = center, se = sqrt(mean((score - center)^2)/length(score)))
}

ids <- sort(unique(lasso$replicate))
trial_fits <- do.call(rbind, lapply(ids, function(j) {
  trials <- strata_samples(j)$trials
  fits <- t(vapply(trials, trial_aipw, c(estimate = 0, se = 0)))
  data.frame(replicate = j, setting = names(trials), aipw = fits[, "estimate"],
             aipw_se = fits[, "se"], row.names = NULL)
}))
d <- merge(lasso, trial_fits, by = c("replicate", "setting"))
stopifnot(nrow(d) == nrow(lasso), !anyDuplicated(d[c("setting", "replicate")]),
          all(is.finite(d$aipw)), all(is.finite(d$aipw_se)))
critical <- qnorm(.975)

compare <- function(setting) {
  a <- d[d$setting == setting, ]
  n <- nrow(a)
  err <- a$estimate - .25
  empirical_sd <- sd(err)
  mean_halfwidth <- mean(a$halfwidth)
  covered <- abs(err) <= a$halfwidth
  aipw_halfwidth <- critical*a$aipw_se
  aipw_covered <- abs(err) <= aipw_halfwidth
  gain <- as.integer(aipw_covered) - as.integer(covered)

  # This diagnostic needs repeated simulated trials. Each half uses the SD of the other half.
  odd <- a$replicate %% 2L == 1L
  split_halfwidth <- critical*ifelse(odd, sd(err[!odd]), sd(err[odd]))
  normal <- pnorm((mean_halfwidth - mean(err))/empirical_sd) -
            pnorm((-mean_halfwidth - mean(err))/empirical_sd)
  selected <- a$select_minus + a$select_middle + a$select_plus
  data.frame(setting, n, mean_selected = mean(selected), empty_selection = sum(selected == 0),
             lasso_aipw_rms_difference = sqrt(mean((a$estimate - a$aipw)^2)),
             lasso_bias = mean(err), lasso_empirical_sd = empirical_sd,
             lasso_mean_se = mean_halfwidth/critical, trial_aipw_mean_se = mean(a$aipw_se),
             lasso_coverage = 100*mean(covered), lasso_mean_width = 2*mean_halfwidth,
             aipw_se_coverage = 100*mean(aipw_covered), aipw_se_mean_width = 2*mean(aipw_halfwidth),
             aipw_se_coverage_gain = 100*mean(gain), gain_mcse = 100*sd(gain)/sqrt(n),
             cross_half_sd_coverage = 100*mean(abs(err) <= split_halfwidth),
             normal_approx_coverage_at_mean_se = 100*normal)
}
results <- do.call(rbind, lapply(unique(lasso$setting), compare))
write.csv(results, file.path(out, "strata_lasso_intervals.csv"), row.names = FALSE)
