# For optimal full GLS, the full fit and the adjusted discrepancy are orthogonal.
# The variance of (full - RCT) therefore equals var(RCT) - var(full). This recovers
# the absolute adjusted-gap test statistic from the archived paired linear fits.
test_pool_fits <- function(fits, test_level) {
    key <- c("scenario", "degree", "rep")
    cols <- c(key, "estimate", "halfwidth")
    has_joint <- "rct_joint_variance" %in% names(fits)
    trial <- fits[fits$method == "trial_gls", c(cols, if (has_joint) "rct_joint_variance")]
    full <- fits[fits$method == "design_gls", cols]
    if (anyDuplicated(trial[key]) || anyDuplicated(full[key])) stop("Repeated trial or full fit")
    paired <- merge(trial, full, by=key, suffixes=c("_trial", "_full"), all=TRUE)
    if (anyNA(paired) || any(paired$halfwidth_full <= 0)) stop("Incomplete paired GLS fits")
    z <- qnorm(.975)
    # Older archives used the joint GLS Wald interval in the standalone RCT column.
    # The current standalone jackknife interval and the TAP joint variance are separate.
    if (has_joint && any(!is.finite(paired$rct_joint_variance) | paired$rct_joint_variance < 0))
        stop("Missing or invalid RCT joint variance for TAP")
    se_trial <- if (has_joint) sqrt(paired$rct_joint_variance) else paired$halfwidth_trial / z
    se_full <- paired$halfwidth_full / z
    if (any(se_trial < se_full - 1e-12*pmax(se_trial,se_full)))
        stop("Full GLS has greater sampling variance than trial-only GLS")
    adjustment_se <- sqrt(pmax(se_trial - se_full, 0) * (se_trial + se_full))
    screen_cutoff <- qnorm(test_level/2, lower.tail=FALSE)
    pooled <- abs(paired$estimate_full - paired$estimate_trial) <= screen_cutoff * adjustment_se
    r <- adjustment_se / se_full
    data.frame(paired[key], method="test_and_pool",
               estimate=ifelse(pooled, paired$estimate_full, paired$estimate_trial),
               halfwidth=se_full*tap_critical(r, test_level), pooled=pooled, ratio=r)
}
