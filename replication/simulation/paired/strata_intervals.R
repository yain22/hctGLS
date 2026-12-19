# Recompute two intervals for each archived GLS point estimate, using the same samples.
# Run Rscript strata_intervals.R from any directory, or supply a results directory.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else file.path(here, "strata_results")
source(file.path(here, "strata_samples.R"))
source(file.path(here, "strata_tap.R"))
source(file.path(here, "..", "..", "..", "R", "test_pool.R"))
source(file.path(dirname(here), "R", "gls_methods.R"))
con <- gzfile(file.path(out, "strata_draws.csv.gz"), "rt")
saved <- read.csv(con)
archive <- subset(saved, method == "fixed_GLS")
close(con)

replay <- function(j) {
  draws <- strata_samples(j)
  do.call(rbind, lapply(names(draws$trials), function(setting) {
    moments <- moment_stack(draws$trials[[setting]], draws$external, degree = 2L)
    fit <- gls_estimate(moments, B = .25)
    full <- gls_estimate(moments)
    trial <- gls_estimate(moments, trial_only=TRUE)
    se <- unname(fit["se"])
    max_shift <- .25 * abs(unname(fit["external_coefficient"])) / se
    data.frame(replicate = j, setting = setting, point = unname(fit["estimate"]),
               se = se, ordinary = qnorm(.975)*se,
               calibrated = unname(fit["halfwidth"]), max_shift = max_shift,
               gap_z = adjusted_control_gap(moments)[["z"]],
               full=unname(full["estimate"]), full_se=unname(full["se"]),
               trial=unname(trial["estimate"]), trial_se=unname(trial["se"]))
  }))
}
fits <- do.call(rbind, lapply(sort(unique(archive$replicate)), replay))
fits <- cbind(fits, paired_tap(fits$full,fits$trial,fits$full_se,fits$trial_se,gap_z=fits$gap_z))
tap <- merge(subset(saved,method=="test_and_pool"),fits,by=c("replicate","setting"),all=TRUE)
stopifnot(nrow(tap)==nrow(fits), !anyDuplicated(tap[c("replicate","setting")]),
          all(tap$pooled.x == tap$pooled.y), max(abs(tap$estimate-tap$tap)) < 1e-12,
          max(abs(tap$halfwidth-tap$tap_half)) < 1e-8,
          max(abs(tap$selected_halfwidth-tap$selected_half)) < 1e-12)
paired <- merge(archive, fits, by = c("replicate","setting"))
stopifnot(nrow(paired) == nrow(archive), !anyDuplicated(paired[c("replicate","setting")]),
          max(abs(paired$point-paired$estimate)) < 1e-12,
          max(abs(paired$calibrated-paired$halfwidth)) < 1e-12)
summarize <- function(setting) {
  z <- paired[paired$setting == setting, ]
  n <- nrow(z)
  error <- abs(z$point - .25)
  normal <- error <= z$ordinary
  bounded <- error <= z$calibrated
  gain <- as.integer(bounded) - as.integer(normal)
  wider <- 2*(z$calibrated - z$ordinary)
  data.frame(setting, n,
    ordinary_coverage = 100*mean(normal), calibrated_coverage = 100*mean(bounded),
    coverage_gain = 100*mean(gain), coverage_gain_mcse = 100*sd(gain)/sqrt(n),
    calibrated_only = sum(bounded & !normal), ordinary_only = sum(normal & !bounded),
    ordinary_width = 2*mean(z$ordinary), calibrated_width = 2*mean(z$calibrated),
    width_gain = mean(wider), width_gain_mcse = sd(wider)/sqrt(n),
    mean_sampling_se = mean(z$se), empirical_sd = sd(z$point),
    mean_standardized_allowance = mean(z$max_shift),
    tap_coverage=100*mean(abs(z$tap-.25) <= z$tap_half), tap_width=2*mean(z$tap_half),
    selected_coverage=100*mean(abs(z$tap-.25) <= z$selected_half),
    selected_width=2*mean(z$selected_half), pooled_percent=100*mean(z$pooled.y))
}
result <- do.call(rbind,lapply(unique(archive$setting), summarize))
write.csv(result, file.path(out,"strata_interval_calibration.csv"), row.names = FALSE)
