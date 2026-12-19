# Both GLS fits use the same trial and covariance, so the variance of their
# difference is the reduction in sampling variance under full borrowing.
paired_tap <- function(full, trial, full_se, trial_se, test_level = .50, gap_z = NULL) {
    stopifnot(all(is.finite(c(full, trial, full_se, trial_se))),
              all(trial_se >= full_se - 1e-12*pmax(trial_se, full_se)), all(full_se > 0))
    adjustment_se <- sqrt(pmax(trial_se - full_se, 0)*(trial_se + full_se))
    pooled <- tap_replay_selection(full, trial, full_se, trial_se, adjustment_se, gap_z, test_level)
    data.frame(tap=ifelse(pooled, full, trial), pooled=pooled,
               tap_half=full_se*tap_critical(adjustment_se/full_se, test_level=test_level),
               selected_half=qnorm(.975)*ifelse(pooled, full_se, trial_se))
}

append_paired_tap <- function(draws, test_level = .50) {
    keys <- c("replicate", "setting")
    full <- draws[draws$method == "full_GLS", ]
    trial <- draws[draws$method == "trial_GLS", ]
    same_order <- order(full$replicate, full$setting)
    full <- full[same_order, ]
    trial <- trial[order(trial$replicate, trial$setting), ]
    stopifnot(!anyDuplicated(full[keys]), !anyDuplicated(trial[keys]),
              identical(full$setting,trial$setting), identical(full$replicate,trial$replicate))
    k <- qnorm(.975)
    result <- paired_tap(full$estimate,trial$estimate,full$halfwidth/k,trial$halfwidth/k,
                         test_level, full$gap_z)
    full$method <- "test_and_pool"
    full$estimate <- result$tap
    full$halfwidth <- result$tap_half
    full$pooled <- result$pooled
    full$selected_halfwidth <- result$selected_half
    draws$pooled <- NA
    draws$selected_halfwidth <- NA_real_
    rbind(draws,full)
}

paired_table_rows <- function(table) {
    methods <- c("Fixed GLS", "", "TAP", "", "Adaptive lasso", "")
    intervals <- c("Bias-calibrated", "Ordinary", "Selection-adjusted", "Selected fit",
                   "Software", "RCT-only SE")
    prefix <- c("calibrated", "ordinary", "tap", "selected", "software", "rct_only_se")
    vapply(seq_along(prefix), function(i) {
        pair <- cbind(sprintf("%.1f",as.numeric(table[[paste0(prefix[i],"_coverage")]])),
                      sprintf("%.3f",as.numeric(table[[paste0(prefix[i],"_width")]])))
        paste0(paste(c(methods[i], intervals[i], as.vector(t(pair))), collapse=" & "), " \\\\")
    }, character(1))
}
