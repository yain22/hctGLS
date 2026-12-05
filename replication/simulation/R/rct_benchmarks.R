# Randomized treatment coefficients and HC2 standard errors.
rct_benchmarks <- function(trial, terms) {
  fit_contrast <- function(formula) {
    fit <- stats::lm(formula, data = trial)
    estimate <- unname(stats::coef(fit)["A"])
    x <- stats::model.matrix(fit)
    leverage <- stats::hatvalues(fit)
    treatment_weight <- drop(x %*% solve(crossprod(x))[, "A"])
    se <- sqrt(sum((treatment_weight * stats::residuals(fit))^2 / (1 - leverage)))
    c(estimate = estimate, se = se)
  }
  rbind(ANOVA = fit_contrast(Y ~ A),
        ANCOVA = fit_contrast(stats::reformulate(c("A", terms), response = "Y")))
}
