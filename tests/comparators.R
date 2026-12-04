library(hctGLS)

# Fixed synthetic cohort. Reference values come from the manuscript replication
# routines for AIPW and ACW and the authors' v0.5 srEC fit for adaptive lasso.
set.seed(17)
trial <- data.frame(age = rnorm(100), arm = sample(rep(0:1, each = 50)))
trial$change <- .4 * trial$arm + trial$age + rnorm(100)
external <- data.frame(age = rnorm(120))
external$change <- external$age + rnorm(120)

check_fit <- function(fit, estimate, se, used, tolerance = 1e-7) {
    expected <- c(estimate, se, estimate - qnorm(.975) * se, estimate + qnorm(.975) * se)
    observed <- unlist(fit[c("estimate", "se", "lower", "upper")], use.names = FALSE)
    stopifnot(max(abs(observed - expected)) < tolerance, fit$n_external_used == used)
}
check_fit(aipw_fit(trial, external, "age", "change", "arm"),
          .574505727851928, .156685707319566, 120)
if (requireNamespace("nleqslv", quietly = TRUE)) {
    acw <- acw_fit(trial, external, "age", "change", "arm")
    check_fit(acw, .574211318671746, .154915612520792, 120)
    stopifnot(acw$calibration_error < 1e-6)
    large <- acw_fit(transform(trial, age = age * 1e7), transform(external, age = age * 1e7),
                     "age", "change", "arm")
    stopifnot(abs(acw$estimate - large$estimate) < 1e-10, abs(acw$se - large$se) < 1e-10)
}
if (all(vapply(c("caret", "glmnet", "MASS", "nleqslv"), requireNamespace,
               logical(1), quietly = TRUE))) {
    rng <- .Random.seed
    selected <- adaptive_lasso_fit(trial, external, "age", "change", "arm")
    check_fit(selected, .592246188783042, .129120478702081, 2, tolerance = 1e-5)
    stopifnot(identical(rng, .Random.seed), length(selected$selected) == selected$n_external_used,
              all(selected$selected %in% seq_len(nrow(external))))
}

# With intercepts only, Li's unit-ratio estimator compares the treated mean
# with the mean of all observed controls, even with unequal allocation.
trial <- data.frame(Y = c(0, 1, 3, 7, 1, 2, 4, 9, 6), A = rep(0:1, c(4, 5)))
external <- data.frame(Y = c(-1, 2, 0, 3))
fit <- aipw_fit(trial, external, character(), treatment_prob = 2/3)
target <- mean(trial$Y[trial$A == 1]) - mean(c(trial$Y[trial$A == 0], external$Y))
stopifnot(abs(fit$estimate - target) < 1e-12)
trial$group <- factor(rep(c("high", "low"), length.out = nrow(trial)), levels = c("high", "low", "unused"))
external$group <- factor(c("low", "high", "low", "high"), levels = c("low", "high", "unused"))
f <- aipw_fit(trial, external, "group")
trial$group <- as.integer(trial$group == "low")
external$group <- as.integer(external$group == "low")
b <- aipw_fit(trial, external, "group")
stopifnot(abs(f$estimate - b$estimate) < 1e-10, abs(f$se - b$se) < 1e-10,
          inherits(try(aipw_fit(trial, transform(external, A = 1L), "group"), silent = TRUE), "try-error"),
          inherits(try(acw_fit(trial, external, "group", treatment_prob = 1), silent = TRUE), "try-error"),
          inherits(try(aipw_fit(trial, transform(external, group = factor(group)), "group"),
                       silent = TRUE), "try-error"))
