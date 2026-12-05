# Numerical inputs to Figures S8–S10 from the six-month cohort.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the cohort RDS and output directory.")
cohort <- readRDS(args[1L])
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

trial <- cohort$trial_all
retained <- trial[trial$model_complete, ]
registry <- cohort$registry_indexed
responders <- subset(registry, complete_X & observed_Y)
profiles <- subset(retained, age >= 8 & duration >= 1 & hba1c0 < 10)

# S8. Count participants, including registry members with no qualifying visit.
arm_counts <- function(d) c(
  randomized = nrow(d),
  missing_week_26 = sum(!d$observed_hba1c_followup),
  missing_baseline_after_week_26_observed = sum(d$observed_hba1c_followup & !d$observed_hba1c0),
  complete = sum(d$model_complete),
  external_prediction = sum(d$model_complete & d$age >= 8 & d$duration >= 1 & d$hba1c0 < 10)
)
screen <- cohort$registry_primary_flow
total <- screen$patients[match("Input registry visits", screen$step)]
stopifnot(length(total) == 1L, is.finite(total), total >= nrow(registry))
counts <- list(
  CGM = arm_counts(subset(trial, A == 1)),
  Control = arm_counts(subset(trial, A == 0)),
  Registry = c(all = total, no_qualifying_visit = total - nrow(registry),
               baseline_criteria = nrow(registry), missing_covariates = sum(!registry$complete_X),
               complete_baseline = sum(registry$complete_X),
               missing_followup_with_complete_baseline = sum(registry$complete_X & !registry$observed_Y),
               observed_followup_with_complete_baseline = nrow(responders))
)
flow <- do.call(rbind, lapply(names(counts), function(g)
  data.frame(group = g, stage = names(counts[[g]]), n = unname(counts[[g]]))))
write.csv(flow, file.path(out, "figure_s8_flow.csv"), row.names = FALSE)
# Keep the earlier output filename for existing replication scripts.
write.csv(flow, file.path(out, "figure_s7_flow.csv"), row.names = FALSE)

# S9. Use available measurements at each visit and within-person change at six months.
groups <- list(CGM = subset(retained, A == 1), Control = subset(retained, A == 0),
               Registry = responders)
visits <- c(Baseline = "hba1c0", Week13 = "hba1c3", SixMonths = "hba1c6")
visit_rows <- change_rows <- list()
for (g in names(groups)) {
  d <- groups[[g]]
  observed_visits <- if (g == "Registry") visits[-2L] else visits
  for (v in names(observed_visits)) {
    x <- na.omit(d[[observed_visits[[v]]]])
    n <- length(x)
    half <- qt(.975, n - 1L) * sd(x) / sqrt(n)
    visit_rows[[length(visit_rows) + 1L]] <- data.frame(
      group = g, visit = v, n = n, mean = mean(x), lower = mean(x) - half, upper = mean(x) + half)
  }
  y <- d$hba1c6 - d$hba1c0
  q <- quantile(y, c(.1, .25, .5, .75, .9), names = FALSE)
  change_rows[[g]] <- data.frame(group = g, n = length(y), mean = mean(y),
                                 p10 = q[1], p25 = q[2], median = q[3], p75 = q[4], p90 = q[5])
}
write.csv(do.call(rbind, visit_rows), file.path(out, "outcome_visits.csv"), row.names = FALSE)
write.csv(do.call(rbind, change_rows), file.path(out, "outcome_changes.csv"), row.names = FALSE)

# S10. The membership model compares trial profiles with registry responders.
# Both standardized differences use the same unweighted pooled standard deviation.
terms <- c("hba1c0", "age", "duration", "male", "pump")
x <- rbind(profiles[terms], responders[terms])
member <- c(rep(1L, nrow(profiles)), rep(0L, nrow(responders)))
fit <- glm(reformulate(terms, "member"), data = data.frame(member, x), family = binomial())
stopifnot(fit$converged, all(is.finite(coef(fit))))
odds <- exp(predict(fit, type = "link")[member == 0])
balance <- do.call(rbind, lapply(terms, function(term) {
  a <- profiles[[term]]
  b <- responders[[term]]
  s <- sqrt((var(a) + var(b)) / 2)
  data.frame(term = term, raw = abs(mean(a) - mean(b)) / s,
             weighted = abs(mean(a) - weighted.mean(b, odds)) / s)
}))
group <- factor(c(ifelse(profiles$A == 1, "Trial CGM", "Concurrent control"),
                  rep("Registry control", nrow(responders))),
                levels = c("Trial CGM", "Concurrent control", "Registry control"))
q <- t(vapply(split(fitted(fit), group), quantile, numeric(5),
              probs = c(.10, .25, .50, .75, .90), names = FALSE))
colnames(q) <- c("q10", "q25", "q50", "q75", "q90")
scores <- data.frame(group = levels(group), n = as.integer(table(group)), q, row.names = NULL)
write.csv(balance, file.path(out, "clinical_balance.csv"), row.names = FALSE)
write.csv(scores, file.path(out, "clinical_source_scores.csv"), row.names = FALSE)
