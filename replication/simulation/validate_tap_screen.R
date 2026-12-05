# Independent evaluation of TAP at the 20% first-stage significance level under 2:1 allocation.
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
screen <- .20
evaluate <- function(id) {
  scenario <- scenarios[id]
  degree <- if (id == 3L) 2L else 1L
  fits <- vapply(seq_len(n), function(j) {
    # Each setting's first 1,000 seed indices were used in Table 1.
    set.seed(20261119L + id * 100000L + 20000L + j)
    trial <- sample_source(300L, scenario, "trial")
    trial$A <- sample(rep(0:1, c(100L, 200L)))
    external <- sample_source(1000L, scenario, "external")
    stack <- moment_stack(trial, external, degree)
    full <- gls_estimate(stack)
    rct <- gls_estimate(stack, trial_only = TRUE)
    # Compute the discrepancy directly, removing its projection onto arm imbalance.
    p <- ncol(stack$H) - 2L
    J <- matrix(0, p, length(stack$Z))
    J[, seq_len(p)] <- diag(p)
    J[, p + 1L + seq_len(p)] <- -diag(p)
    d <- numeric(length(stack$Z))
    d[2L * p + 2:3] <- c(-1, 1)
    d <- drop(d - d %*% stack$V %*% t(J) %*% solve(J %*% stack$V %*% t(J)) %*% J)
    s <- sqrt(drop(d %*% stack$V %*% d))
    Tstat <- sum(d * stack$Z) / s
    pool <- abs(Tstat) <= qnorm(1 - screen / 2)
    c(estimate = unname(if (pool) full["estimate"] else rct["estimate"]),
      pooled = pool, se = unname(full["se"]), ratio = unname(abs(full["external_coefficient"]) * s / full["se"]))
  }, numeric(4))
  fit_half <- fits["se", ] * tap_critical(fits["ratio", ], test_level = screen, level = .95)
  covered <- mean(abs(fits["estimate", ]) <= fit_half)
  data.frame(setting = substr(scenario, 1, 2), n_treatment = 200L,
             n_control = 100L, n_external = 1000L, replicates = n, screen = screen,
             pooled_percent = 100 * mean(fits["pooled", ]), coverage_percent = 100 * covered,
             coverage_mcse_pp = 100 * sqrt(covered * (1 - covered) / n),
             mean_width = 2 * mean(fit_half), rmse = sqrt(mean(fits["estimate", ]^2)))
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
results <- do.call(rbind, lapply(seq_along(scenarios), evaluate))
out <- file.path(here, "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(results, file.path(out, "tap_screen_validation.csv"), row.names = FALSE)
print(results, row.names = FALSE)
