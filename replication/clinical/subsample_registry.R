# Run from the manuscript root using a private cohort RDS or the two source archives.
# Output contains summaries of repeated probability samples only.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L) {
  cohorts <- readRDS(args[1L])
} else if (length(args) == 2L) {
  adapter_dir <- "clinical/cohort"
  builder <- file.path(adapter_dir, "cohort_6m.R")
  source(builder)
  cohorts <- load_cgm_hct_6m_cohorts(adapter_dir, cgm_6m_spec(args[1], args[2]), builder_path = builder)
} else {
  stop("Supply the six-month cohort RDS, or the JDRF and T1D Exchange archives.")
}
registry <- cohorts$external_primary
trial <- subset(cohorts$trial, model_complete & hba1c0 < 10 & age >= 8 & duration >= 1)
basis <- ~ hba1c0 + age + duration + male + pump
Z <- model.matrix(basis, registry)
trial_average <- colMeans(model.matrix(basis, trial))
y <- registry$Y
pi_e <- ifelse(y < 0, 0.8, 0.25)
benchmark <- sum(trial_average * lm.fit(Z, y)$coefficients)
fixed_gram <- crossprod(Z)

set.seed(20261125)
repetitions <- 3000L
estimates <- matrix(NA_real_, repetitions, 3L,
                    dimnames = list(NULL, c("Unweighted", "Design-weighted", "Known Gram matrix")))
sizes <- integer(repetitions)
for (j in seq_len(repetitions)) {
  keep <- runif(nrow(Z)) < pi_e
  sizes[j] <- sum(keep)
  fit_raw <- lm.fit(Z[keep, , drop = FALSE], y[keep])
  fit_w <- lm.wfit(Z[keep, , drop = FALSE], y[keep], 1 / pi_e[keep])
  known_gram_coef <- solve(fixed_gram, crossprod(Z[keep, , drop = FALSE], y[keep] / pi_e[keep]))
  estimates[j, ] <- c(sum(trial_average * fit_raw$coefficients),
                      sum(trial_average * fit_w$coefficients),
                      sum(trial_average * known_gram_coef))
}
stopifnot(all(is.finite(estimates)))
errors <- estimates - benchmark
bias <- colMeans(errors)
sampling_sd <- apply(estimates, 2L, sd)
result <- data.frame(method = colnames(estimates), repetitions = repetitions,
                     registry_n = nrow(Z), trial_n = nrow(trial),
                     expected_sample_n = sum(pi_e), mean_sample_n = mean(sizes),
                     complete_cohort_mean_prediction = benchmark,
                     sampling_bias = bias, bias_mcse = sampling_sd / sqrt(repetitions),
                     sampling_sd = sampling_sd, rmse = sqrt(colMeans(errors^2)),
                     row.names = NULL)
write.csv(result, "clinical/results/known_sampling_experiment.csv", row.names = FALSE)
