# Refit the AIPW, ACW and adaptive-lasso entries of Table S5.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the cohort RDS and output CSV.")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
simulation <- file.path(dirname(dirname(normalizePath(script))), "simulation")
source(file.path(simulation, "R", "gao_methods.R"))
official <- gao_load_official(file.path(simulation, "vendor", "SelectiveIntegrative"))

cohort <- readRDS(args[1])
trial <- subset(cohort$trial, model_complete)
external <- subset(cohort$registry_indexed, complete_X & observed_Y)
basis <- c("hba1c0", "age", "duration", "male", "pump")
e <- cohort$spec$trial_assignment_probability
stopifnot(identical(e, 0.5), all(external$A == 0))

fit_aipw <- function(rct, ext) {
  cols <- c("A", "Y", basis)
  d <- rbind(transform(rct[cols], R = 1L), transform(ext[cols], R = 0L))
  outcome <- reformulate(basis, "Y")
  source_fit <- glm(reformulate(basis, "R"), data = d, family = binomial())
  treated <- d$R == 1L & d$A == 1L
  control <- d$A == 0L
  treated_fit <- lm(outcome, data = d[treated, ])
  control_fit <- lm(outcome, data = d[control, ])
  stopifnot(source_fit$converged, all(is.finite(c(coef(source_fit),
            coef(treated_fit), coef(control_fit)))))
  m1 <- predict(treated_fit, newdata = d)
  m0 <- predict(control_fit, newdata = d)
  p <- pmin(1 - 1e-6, pmax(1e-6, fitted(source_fit)))
  H <- d$R * (m1 - m0) + treated / e * (d$Y - m1) -
    control * p / (1 - e * p) * (d$Y - m0)
  groups <- ifelse(treated, "T", ifelse(d$R == 1L, "C", "E"))
  variance_sum <- sum(vapply(split(H, groups), function(x) length(x) * var(x), numeric(1)))
  list(estimate = sum(H) / nrow(rct), se = sqrt(variance_sum) / nrow(rct),
       clipped = sum(p != fitted(source_fit)))
}

aipw <- fit_aipw(trial, external)
acw <- gao_paper_acw(trial, external, basis, e)
selective <- gao_official(trial, external, official, basis, e)
lasso <- subset(selective, method == "Gao_official_acw.lasso")
stopifnot(nrow(lasso) == 1L)
estimate <- c(aipw$estimate, acw$estimate, lasso$estimate)
se <- c(aipw$se, acw$se, lasso$se)
stopifnot(all(is.finite(estimate)), all(is.finite(se) & se > 0))
z <- qnorm(0.975)
result <- data.frame(method = c("AIPW", "ACW", "Adaptive lasso"), trial_n = nrow(trial),
                     registry_n = nrow(external), estimate, sampling_se = se,
                     lower = estimate - z * se, upper = estimate + z * se,
                     external_controls_used = c(nrow(external), nrow(external),
                                                round(lasso$retained * nrow(external))))
write.csv(result, args[2L], row.names = FALSE)
