# Independent evaluation of TAP at the 50% first-stage significance level under 2:1 allocation.
# Run from any directory: Rscript validate_tap_screen.R [replicates per setting]
args <- commandArgs(TRUE)
n <- if (length(args)) as.integer(args[1L]) else 5000L
stopifnot(length(n) == 1L, !is.na(n), n > 1L, n <= 50000L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
here <- dirname(normalizePath(script))
source(file.path(here, "R", "gls_methods.R"))
source(file.path(dirname(dirname(here)), "R", "test_pool.R"))
scenarios <- c("S0_covariates", "S1_external_selection", "S2_projection",
               "S3_trial_selection", "S4_shared_selection")
screen <- .50
evaluate <- function(id) {
  scenario <- scenarios[id]
  degree <- if (id == 3L) 2L else 1L
  fits <- vapply(seq_len(n), function(j) {
    # These validation seeds are independent of the Table 1 seeds.
    set.seed(73000000L + id * 100000L + j)
    trial <- sample_source(450L, scenario, "trial")
    trial$A <- sample(rep(0:1, c(150L, 300L)))
    external <- sample_source(1000L, scenario, "external")
    stack <- moment_stack(trial, external, degree)
    full <- gls_estimate(stack)
    rct <- gls_estimate(stack, trial_only = TRUE)
    gap <- adjusted_control_gap(stack)
    s <- gap[["se"]]
    pool <- abs(gap[["z"]]) <= qnorm(1 - screen / 2)
    c(estimate = unname(if (pool) full["estimate"] else rct["estimate"]),
      rct_estimate = unname(rct["estimate"]),
      pooled = pool, se = unname(full["se"]), ratio = unname(abs(full["external_coefficient"]) * s / full["se"]))
  }, numeric(5))
  fit_half <- fits["se", ] * tap_critical(fits["ratio", ], test_level = screen, level = .95)
  covered <- mean(abs(fits["estimate", ]) <= fit_half)
  # The treatment effect is zero in every validation setting.
  tap_rmse <- sqrt(mean(fits["estimate", ]^2))
  rct_rmse <- sqrt(mean(fits["rct_estimate", ]^2))
  data.frame(setting = substr(scenario, 1, 2), n_treatment = 300L,
             n_control = 150L, n_external = 1000L, replicates = n, screen = screen,
             pooled_percent = 100 * mean(fits["pooled", ]), coverage_percent = 100 * covered,
             coverage_mcse_pp = 100 * sqrt(covered * (1 - covered) / n),
             mean_width = 2 * mean(fit_half), rmse = tap_rmse, rct_rmse = rct_rmse,
             rmse_reduction_percent = 100 * (1 - tap_rmse / rct_rmse))
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
results <- do.call(rbind, lapply(seq_along(scenarios), evaluate))
out <- file.path(here, "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(results, file.path(out, "tap_screen_validation.csv"), row.names = FALSE)
print(results, row.names = FALSE)
