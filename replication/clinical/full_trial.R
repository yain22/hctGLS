# Rscript replication/clinical/full_trial.R cohort.rds aggregate_results.csv
# Alternatively provide the trial ZIP, external ZIP, and output CSV.
# Add --unit-weights to obtain unweighted full GLS on the same eligible profiles.
# With both ZIP files, --no-upper-limit rebuilds the registry without the baseline HbA1c cutoff.
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
clinical <- dirname(normalizePath(script))
source(file.path(clinical, "..", "..", "R", "rct_jackknife.R"))
unit_weights <- "--unit-weights" %in% args
no_limit <- "--no-upper-limit" %in% args
args <- args[!args %in% c("--unit-weights", "--no-upper-limit")]
if (length(args) == 2L) {
  if (no_limit) stop("Supply both study ZIP files to rebuild the registry without its HbA1c limit.")
  cohort <- readRDS(args[1L])
} else if (length(args) == 3L) {
  adapter <- file.path(clinical, "cohort")
  builder <- file.path(adapter, "cohort_6m.R")
  source(builder)
  spec <- cgm_6m_spec(args[1L], args[2L], hba1c_upper = if (no_limit) Inf else 10)
  cohort <- load_cgm_hct_6m_cohorts(adapter, spec, builder_path = builder)
} else stop("Supply a cohort RDS or the two clinical archives, followed by the aggregate output CSV.")

trial <- subset(cohort$trial, model_complete)
external <- subset(cohort$registry_indexed, complete_X)
variables <- c("hba1c0", "age", "duration", "male", "pump")
x <- as.matrix(trial[variables])
z <- cbind(1, as.matrix(external[variables]))
response <- as.logical(external$observed_Y)
zr <- z[response, , drop = FALSE]
w <- rep(1, nrow(zr))
if (!unit_weights) {
  prob <- glm.fit(z, as.numeric(response), family = binomial())$fitted.values
  w <- 1 / prob[response]
}
outcome <- lm.wfit(zr, external$Y[response], w)
beta <- outcome$coefficients[-1L]
gram <- crossprod(zr, zr * w)
score <- matrix(0, nrow(z), ncol(z))
score[response, ] <- zr * (w * outcome$residuals)
if (!unit_weights) {
  info <- crossprod(z, z * (prob * (1 - prob)))
  cross <- crossprod(zr, zr * (w * outcome$residuals * (1 - prob[response])))
  score <- score - (z * (response - prob)) %*% solve(info, t(cross))
}
coefficient_if <- score %*% solve(gram)
hba1c_upper <- cohort$spec$hba1c_upper
# Cohorts built before this field was recorded used a strict upper limit of 10%.
if (is.null(hba1c_upper)) hba1c_upper <- 10
eligible <- with(trial, age >= 8 & duration >= 1 & hba1c0 < hba1c_upper)

arm_fit <- function(included, need_gap = FALSE) {
  rows <- lapply(c(1L, 0L), function(a) which(included & trial$A == a))
  n <- lengths(rows)
  fraction <- n / sum(n)
  hx <- lapply(rows, function(i) colMeans(x[i, , drop = FALSE]))
  my <- vapply(rows, function(i) mean(trial$Y[i]), numeric(1))
  xc <- Map(function(i, m) sweep(x[i, , drop = FALSE], 2, m), rows, hx)
  yc <- Map(function(i, m) trial$Y[i] - m, rows, my)
  xx <- Map(function(m, k) crossprod(m) / k^2, xc, n)
  xy <- Map(function(m, v, k) drop(crossprod(m, v)) / k^2, xc, yc, n)
  A <- xx[[1L]] + xx[[2L]]
  slope <- solve(A, xy[[1L]] + xy[[2L]])
  imbalance <- hx[[1L]] - hx[[2L]]
  estimate <- my[1L] - my[2L] - sum(slope * imbalance)
  effect_if <- numeric(nrow(trial))
  for (j in 1:2) {
    effect_if[rows[[j]]] <- c(1, -1)[j] * (yc[[j]] - drop(xc[[j]] %*% slope)) / n[j]
  }
  if (!need_gap) return(list(estimate = estimate, effect_if = effect_if))
  gap_if <- numeric(nrow(trial))
  pooled <- fraction[1L] * hx[[1L]] + fraction[2L] * hx[[2L]]
  J <- fraction[1L] * xx[[1L]] - fraction[2L] * xx[[2L]]
  gap_slope <- drop(solve(A, J %*% beta + xy[[2L]]))
  gap <- sum(c(1, pooled) * outcome$coefficients) - my[2L] - sum(imbalance * gap_slope)
  for (j in 1:2) {
    sign <- c(1, -1)[j]
    i <- rows[[j]]
    gap_if[i] <- (fraction[j] * drop(xc[[j]] %*% beta) -
                  (j == 2L) * yc[[j]] - sign * drop(xc[[j]] %*% gap_slope)) / n[j]
  }
  list(estimate = estimate, effect_if = effect_if, gap = gap, gap_if = gap_if,
       fraction = fraction[1L], pooled = pooled, imbalance = imbalance)
}

sub <- arm_fit(eligible, need_gap = TRUE)
full <- arm_fit(rep(TRUE, nrow(trial)))
external_if <- drop(coefficient_if %*% c(1, sub$pooled))
# The eligible groups' share of the pooled profiles is random when conditioning
# only on the full trial arm sizes. Differentiate its numerator and denominator.
eligible_rate <- ave(as.numeric(eligible), trial$A)
share_if <- (trial$A - sub$fraction) * (eligible - eligible_rate) / sum(eligible)
pooled_gap_if <- sub$gap_if + sum(sub$imbalance * beta) * share_if

intervals <- function(name, fit, gap_if, rows) {
  var_effect <- sum(fit$effect_if^2)
  var_gap <- sum(gap_if^2) + sum(external_if^2)
  joint <- sum(fit$effect_if * gap_if)
  bound <- if (unit_weights) 0 else c(Inf, 0, 0.25, 0.5)
  a <- -joint / (var_gap + bound^2)
  estimate <- fit$estimate + a * sub$gap
  se <- sqrt(var_effect + 2 * a * joint + a^2 * var_gap)
  shift <- numeric(length(bound))
  finite <- is.finite(bound)
  shift[finite] <- abs(a[finite]) * bound[finite] / se[finite]
  critical <- vapply(shift, function(u) uniroot(
    function(t) pnorm(t-u) - pnorm(-t-u) - .95, c(0,u+8), tol=1e-12)$root, numeric(1))
  lower <- estimate - critical * se
  upper <- estimate + critical * se
  jackknife_se <- rep(NA_real_, length(bound))
  if (!unit_weights) {
    jk <- rct_gls_jackknife(trial$Y[rows], trial$A[rows], x[rows, , drop = FALSE])
    stopifnot(abs(jk[["estimate"]] - fit$estimate) < 1e-10,
              abs(jk[["joint_variance"]] - var_effect) < 1e-10)
    standalone <- is.infinite(bound)
    jackknife_se[standalone] <- jk[["se"]]
    lower[standalone] <- jk[["lower"]]
    upper[standalone] <- jk[["upper"]]
  }
  data.frame(target = name, trial_n = length(rows), borrowing_n = sum(eligible), B = bound,
             gap = sub$gap, gap_se = sqrt(var_gap), covariance = joint,
             coefficient = a, estimate = estimate, sampling_se = se,
             rct_jackknife_se = jackknife_se, lower = lower, upper = upper,
             registry_responders = sum(response))
}
result <- rbind(intervals("Complete trial", full, pooled_gap_if, seq_len(nrow(trial))),
                intervals("Shared eligibility", sub, sub$gap_if, which(eligible)))
write.csv(result, tail(args, 1L), row.names = FALSE)
