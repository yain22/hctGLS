# For optimal full GLS, the full fit and the adjusted discrepancy are orthogonal.
# The variance of (full - RCT) therefore equals var(RCT) - var(full). This recovers
# the absolute adjusted-gap test statistic from the archived paired linear fits.
test_pool_fits <- function(fits, test_level = .50) {
    key <- c("scenario", "degree", "rep")
    cols <- c(key, "estimate", "halfwidth")
    has_joint <- "rct_joint_variance" %in% names(fits)
    trial <- fits[fits$method == "trial_gls", c(cols, if (has_joint) "rct_joint_variance")]
    full <- fits[fits$method == "design_gls", c(cols, intersect("gap_z", names(fits)))]
    if (anyDuplicated(trial[key]) || anyDuplicated(full[key])) stop("Repeated trial or full fit")
    paired <- merge(trial, full, by=key, suffixes=c("_trial", "_full"), all=TRUE)
    if (anyNA(paired[setdiff(names(paired), "gap_z")]) || any(paired$halfwidth_full <= 0))
        stop("Incomplete paired GLS fits")
    z <- qnorm(.975)
    # Archives without a joint variance stored the corresponding analytic Wald half-width.
    if (has_joint && any(!is.finite(paired$rct_joint_variance) | paired$rct_joint_variance < 0))
        stop("Missing or invalid RCT joint variance for TAP")
    se_trial <- if (has_joint) sqrt(paired$rct_joint_variance) else paired$halfwidth_trial / z
    se_full <- paired$halfwidth_full / z
    if (any(se_trial < se_full - 1e-12*pmax(se_trial,se_full)))
        stop("Full GLS has greater sampling variance than trial-only GLS")
    adjustment_se <- sqrt(pmax(se_trial - se_full, 0) * (se_trial + se_full))
    pooled <- tap_replay_selection(paired$estimate_full, paired$estimate_trial, se_full,
                                   se_trial, adjustment_se, paired$gap_z, test_level)
    r <- adjustment_se / se_full
    data.frame(paired[key], method="test_and_pool",
               estimate=ifelse(pooled, paired$estimate_full, paired$estimate_trial),
               halfwidth=se_full*tap_critical(r, test_level), pooled=pooled, ratio=r)
}
