# Fixed-stratum working sensitivities, after fit_cgm.R. Reads the same local inputs.
args <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(here, "penalty_methods.R"))
if (length(args) == 1L) {
  cohort <- readRDS(args[1])
} else if (length(args) == 2L) {
  adapter <- file.path(here, "cohort")
  builder <- file.path(adapter, "cohort_6m.R")
  source(builder)
  cohort <- load_cgm_hct_6m_cohorts(adapter, cgm_6m_spec(args[1], args[2]), builder_path = builder)
} else {
  stop("Supply a local cohort RDS, or the JDRF and T1D Exchange archives.")
}
out <- file.path(here, "results")
all_trial <- if (is.null(cohort$trial_all)) cohort$trial else cohort$trial_all
eligible <- with(all_trial, age >= 8 & duration >= 1 & hba1c0 < 10)
retained <- all_trial$model_complete & !is.na(eligible) & eligible
t <- all_trial[retained, ]
features <- c("hba1c0", "age", "duration", "male", "pump")
y <- cbind(as.matrix(t[features]), Y = t$Y)
zbar <- c(1, colMeans(y[, features]))
coefs <- subset(read.csv(file.path(out, "external_coefficients.csv")), summary == "Response-weighted")
stopifnot(identical(as.character(coefs$coefficient), c("intercept", features)))
gamma <- coefs$estimate
vc <- as.matrix(read.csv(file.path(out, "weighted_coefficient_covariance.csv"), row.names = 1))
v_eta <- drop(crossprod(zbar, vc %*% zbar))

cohort_retention <- function(label, groups) {
  do.call(rbind, lapply(split(seq_len(nrow(all_trial)), list(groups, all_trial$A), drop = TRUE), function(idx) {
    data.frame(classification = label, group = groups[idx[1]], arm = all_trial$A[idx[1]],
               randomized = length(idx), known_eligible = sum(eligible[idx], na.rm = TRUE),
               eligibility_unknown = sum(is.na(eligible[idx])), retained = sum(retained[idx]))
  }))
}
central <- ifelse(is.na(all_trial$hba1c0), "Missing", ifelse(all_trial$hba1c0 >= 7, "At least 7", "Below 7"))
ret <- rbind(cohort_retention("Release study group", as.character(all_trial$substudy_raw)),
             cohort_retention("Measured central HbA1c", central))
write.csv(ret, file.path(out, "cohort_arm_retention.csv"), row.names = FALSE)

# Retain all three age groups and both measured HbA1c categories in the
# primary proxy. The low-HbA1c protocol stratified only by unavailable site.
proxy <- function(primary) {
  ifelse(primary, paste("Primary", t$age_group, ifelse(t$hba1c0 <= 8, "low", "high")), "Secondary")
}
run <- function(label, s, standardize) {
  k <- ncol(y)
  size <- nrow(y)
  mix <- table(s) / size
  means <- matrix(0, 2, k)
  scores <- matrix(0, size, 2*k+1L)
  for (a in c(1L, 0L)) {
    arm_size <- sum(t$A == a)
    pos <- 2L - a
    cols <- seq_len(k) + (pos-1L)*k
    for (level in names(mix)) {
      idx <- which(t$A == a & s == level)
      stopifnot(length(idx) > 1)
      weight <- if (standardize) unname(mix[level]) else length(idx)/arm_size
      center <- colMeans(y[idx, , drop = FALSE])
      resid <- sweep(y[idx, , drop = FALSE], 2L, center)
      means[pos, ] <- means[pos, ] + weight * center
      scores[idx, cols] <- weight * resid / length(idx)
      scores[idx, ncol(scores)] <- drop(resid[, features, drop = FALSE] %*% gamma[-1L])/size
    }
  }
  v <- crossprod(scores)
  v[nrow(v), nrow(v)] <- v[nrow(v), nrow(v)] + v_eta
  m <- list(Z = c(means[1L, ], means[2L, ], sum(zbar * gamma)), V = v,
            H = rbind(cbind(diag(k), 0), cbind(diag(k)[, -k], 0, diag(k)[, k]),
                      c(rep(0, k), 1)), f = c(rep(0, k-1L), 1, -1))
  q <- penalty_reduction(m)
  tr_se <- sqrt(q$sigma0^2 + (q$a0b*q$s)^2)
  th <- subset(penalty_point_estimates(m, .5), method == "design_REML_95")
  zcrit <- qnorm(.975)
  data.frame(analysis = label, strata = length(mix), adjusted_gap = q$D, s_star = q$s, T = q$T,
             a0b = q$a0b, trial = q$trial, trial_lo = q$trial-zcrit*tr_se,
             trial_hi = q$trial+zcrit*tr_se, full = q$tau0,
             full_lo = q$tau0-zcrit*q$sigma0, full_hi = q$tau0+zcrit*q$sigma0,
             thresholded = th$estimate, retained_fraction = th$psi_rule/th$T, sigma0 = q$sigma0,
             critical_r_upper = th$critical_r_upper, critical_b_upper = th$critical_b_upper)
}
release_proxy <- proxy(t$substudy_raw == "Primary")
results <- rbind(run("Pooled primary analysis", rep("All", nrow(t)), FALSE),
                 run("Release-label covariance only", release_proxy, FALSE),
                 run("Release-label standardized", release_proxy, TRUE),
                 run("Central-HbA1c standardized", proxy(t$hba1c0 >= 7), TRUE))
write.csv(results, file.path(out, "stratified_gls.csv"), row.names = FALSE)
