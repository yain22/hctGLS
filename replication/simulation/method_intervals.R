# Refit the first S0 trial after installing hctGLS and its comparator dependencies.
# Rscript method_intervals.R [output.csv]
library(hctGLS)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
here <- dirname(normalizePath(script))
generator <- file.path(here, "R", "gls_methods.R")
if (!file.exists(generator)) {
    generator <- file.path(here, "simulation_implementation", "fits", "gls_methods.R")
}
source(generator)

# Table 1, S0, replicate 1. Preserve the draw order in refit_recruitment.R.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261119L + 100000L + 1L)
trial <- sample_source(300L, "S0_covariates", "trial")
trial$A <- sample(rep(0:1, c(100L, 200L)))
external <- sample_source(1000L, "S0_covariates", "external")
terms <- study_basis(trial)
hr <- as.matrix(trial[terms])
he <- as.matrix(external[terms])
level <- .95

weighted <- external_regression(external$Y, he, inclusion_prob = external$pi)
moments <- trial_moments(trial$Y, trial$A, hr, weighted)
raw <- trial_moments(trial$Y, trial$A, hr, external_regression(external$Y, he))
fixed <- lapply(c(0, .25, .50), function(B) {
    fit <- gls_fit(moments, method = "fixed", B = B)
    fixed_interval(fit, level = level)[c("estimate", "lower", "upper")]
})
tap <- test_and_pool(moments, test_level = .20, level = level)

wald <- function(fit) {
    half <- qnorm((1 + level) / 2) * fit$se
    c(estimate = fit$estimate, lower = fit$estimate - half, upper = fit$estimate + half)
}
out <- rbind(
    rct_gls_jackknife(trial$Y, trial$A, hr, level)[c("estimate", "lower", "upper")],
    wald(gls_fit(raw, method = "full")),
    wald(aipw_fit(trial, external, terms, treatment_prob = 2/3)),
    wald(acw_fit(trial, external, terms, treatment_prob = 2/3)),
    wald(adaptive_lasso_fit(trial, external, terms, treatment_prob = 2/3)),
    do.call(rbind, fixed),
    unlist(tap[c("estimate", "lower", "upper")])
)
result <- data.frame(
    method = c("RCT-only GLS", "Unweighted full GLS", "AIPW", "ACW", "Adaptive lasso",
               "Design-weighted GLS (B = 0)", "Design-weighted GLS (B = 0.25)",
               "Design-weighted GLS (B = 0.50)", "Design-weighted GLS (TAP)"),
    out, confidence_level = level, row.names = NULL
)
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) write.csv(result, args[1L], row.names = FALSE) else print(result)
