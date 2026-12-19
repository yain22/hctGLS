# Invert Pr(|Z| <= z) without rounding 1 - level to 1. At the smallest
# levels the linear term has relative error O(level^2), below machine precision.
tap_normal_critical <- function(level) {
    if (level < 1e-8) return(level * sqrt(pi/2))
    if (level < .1) return(sqrt(stats::qchisq(level, df = 1)))
    stats::qnorm((1 - level) / 2, lower.tail = FALSE)
}

tap_cutoff <- function(test_level) {
    if (test_level < .Machine$double.xmin)
        return(stats::qnorm(log(test_level) - log(2), lower.tail = FALSE, log.p = TRUE))
    stats::qnorm(test_level / 2, lower.tail = FALSE)
}

# Selection-adjusted Gaussian critical values in units of the full-borrowing SE.
# The conditional absolute-normal coverage decreases with r for every gap and
# every branch. Rounding r upward therefore protects each ratio in that bin.
tap_critical <- function(r, test_level = .50, level = .95) {
    k <- tap_cutoff(test_level)
    z <- tap_normal_critical(level)
    if (any(!is.finite(r)) || any(r < 0)) stop("Invalid test-and-pool variance ratio")
    hyp <- ifelse(r > 1, r * sqrt(1 + (1 / pmax(1, r))^2), sqrt(1 + pmin(1, r)^2))
    # In either branch the centre is within k*r of the RCT-only estimate.
    envelope <- z * hyp + k * r
    h <- envelope
    use <- r > 0 & r <= 3 & k <= 4 & level >= .2 & level <= .999
    if (!any(use)) return(h)
    index <- ceiling(r[use] * 4000)
    upper <- sort(unique(index)) / 4000
    mass <- function(h, m) stats::pnorm(h - m) - stats::pnorm(-h - m)
    limit <- ceiling(k + 8)
    candidate <- function(r) {
        if (r == 0) return(z)
        coverage <- function(t, h) {
            change <- stats::integrate(function(x) stats::dnorm(x - t) *
                (mass(h, r*t) - mass(h, r*(t-x))), -k, k, rel.tol = 1e-9)$value
            mass(h / sqrt(1 + r^2), 0) + change
        }
        target <- level + .000025
        worst <- function(h) stats::optimize(coverage, c(0, limit), h = h)$objective
        stats::uniroot(function(h) worst(h) - target,
                       c(z, z*sqrt(1 + r^2) + k*r + .1), tol = 1e-9)$root
    }
    # Interpolation only proposes critical values. Check each distinct upper
    # ratio against all gap values, including the tails, before accepting it.
    knot_ids <- sort(unique(as.vector(outer(floor(upper*100), -2:3, "+"))))
    knots <- knot_ids[knot_ids >= 0] / 100
    curve <- stats::splinefun(knots, vapply(knots, candidate, numeric(1)), method="monoH.FC")
    proposed <- curve(upper)
    t <- seq(0, limit, by=.005)
    x <- seq(-k, k, length.out=65L)
    dx <- k/32
    weights <- c(1, rep(c(4, 2), 31), 4, 1) * dx/3
    tx <- outer(t, x, "-")
    density <- sweep(stats::dnorm(tx), 2, weights, "*")
    pool_prob <- stats::pnorm(k - t) - stats::pnorm(-k - t)
    coarse <- seq(1L, length(t), by=8L)
    # Uniform bounds on the first four derivatives of the normal density
    # bound composite Simpson error. Interpolation in t loses at most
    # 2*dnorm(1)*(1+r^2)*step^2/8 on each interval.
    j <- 0:4
    m <- 2^((j-1)/2) * gamma((j+1)/2) / pi
    certified <- function(r, h) {
        baseline <- mass(h/sqrt(1+r^2), 0)
        if (baseline - stats::pnorm(k-limit) < level) return(FALSE)
        m4 <- m[5] + 8*m[4]*m[1]*r + 12*m[3]*m[2]*r^2 +
            8*m[2]*m[3]*r^3 + 2*m[1]*m[4]*r^4
        error <- 2*k*dx^4*m4/180 + 2e-12
        curvature <- 2*stats::dnorm(1)*(1+r^2)
        prob <- function(ids) baseline + pool_prob[ids]*mass(h,r*t[ids]) -
            rowSums(density[ids,,drop=FALSE] * mass(h, r*tx[ids,,drop=FALSE]))
        p <- prob(coarse)
        refine <- which(pmin(p[-1], p[-length(p)]) - error - curvature*.04^2/8 < level)
        if (!length(refine)) return(TRUE)
        ids <- sort(unique(as.vector(outer(coarse[refine], 0:8, "+"))))
        min(prob(ids)) - error - curvature*.005^2/8 >= level
    }
    for (i in seq_along(upper)) {
        limit_h <- z*sqrt(1+upper[i]^2) + k*upper[i]
        # The analytic envelope also covers cases where quadrature loses precision.
        while (proposed[i] < limit_h && !certified(upper[i], proposed[i]))
            proposed[i] <- min(limit_h, proposed[i] + .0001)
    }
    h[use] <- pmin(envelope[use], proposed[match(index, sort(unique(index)))])
    h
}

# Recover the first-stage decision from paired archived fits when the directly
# measured, standardized control gap was not saved.
tap_replay_selection <- function(full, trial, full_se, trial_se, adjustment_se,
                                 gap_z, test_level) {
    cutoff <- tap_cutoff(test_level)
    if (is.null(gap_z)) gap_z <- rep(NA_real_, length(full))
    stopifnot(length(gap_z) == length(full), !any(is.infinite(gap_z)))
    missing <- is.na(gap_z)
    tolerance <- 64 * .Machine$double.eps * pmax(trial_se, full_se)
    if (any(missing & trial_se - full_se <= tolerance))
        stop("The archived fits cannot identify the TAP decision when their sampling variances coincide. Supply the standardized adjusted control gap (gap_z) from the trial.")
    pooled <- abs(gap_z) <= cutoff
    pooled[missing] <- abs(full[missing] - trial[missing]) <= cutoff * adjustment_se[missing]
    pooled
}

test_and_pool <- function(moments, test_level = .50, level = .95, diagnostic = FALSE) {
    for (p in list(test_level, level)) {
        if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1)
            stop("test_level and level must lie strictly between zero and one")
    }
    if (!is.logical(diagnostic) || length(diagnostic) != 1L || is.na(diagnostic))
        stop("diagnostic must be TRUE or FALSE")
    fit <- gls_fit(moments, method="full")
    if (!is.finite(fit$T) || !is.finite(fit$gap_se) || fit$gap_se <= 0 ||
        !is.finite(fit$trial_estimate) || !is.finite(fit$se) || fit$se <= 0)
        stop("An identifiable external gap and positive full-borrowing SE are required")
    k <- tap_cutoff(test_level)
    pooled <- abs(fit$T) <= k
    estimate <- if (pooled) fit$estimate else fit$trial_estimate
    r <- abs(fit$external_coefficient) * fit$gap_se / fit$se
    critical <- tap_critical(r, test_level, level)
    half <- critical * fit$se
    adjustment_se <- r * fit$se
    scale <- max(adjustment_se, fit$se)
    trial_se <- scale * sqrt((fit$se/scale)^2 + (adjustment_se/scale)^2)
    if (!is.finite(half) || !is.finite(trial_se)) stop("Interval exceeds numeric range")
    answer <- list(estimate=estimate, lower=estimate-half, upper=estimate+half,
        halfwidth=half, critical=critical, pooled=pooled, D=fit$D, gap_se=fit$gap_se,
        T=fit$T, p_value=2*stats::pnorm(-abs(fit$T)), full_estimate=fit$estimate,
        trial_estimate=fit$trial_estimate, full_se=fit$se, trial_se=trial_se,
        adjustment_se=adjustment_se, test_level=test_level, level=level)
    if (diagnostic) {
        width <- tap_normal_critical(level) *
            (if (pooled) fit$se else trial_se)
        answer$selected_interval <- c(lower=estimate-width, upper=estimate+width)
    }
    structure(answer, class="hct_tap")
}

tap_variance <- function(fit, delta = 0) {
    if (!inherits(fit, "hct_tap")) stop("fit must come from test_and_pool()")
    if (!is.numeric(delta) || !is.null(dim(delta)) || any(!is.finite(delta)))
        stop("delta must be a vector of finite true discrepancies in outcome units")
    k <- tap_cutoff(fit$test_level)
    t <- abs(delta)/fit$gap_se
    # W = T 1{|T| > k}. Subtract the constant t before forming its moments:
    # on rejection W-t = T-t, and on pooling W-t = -t.
    var_w <- rep(1, length(t))
    active <- t <= k + 40
    v <- t[active]
    a <- -k-v
    b <- k-v
    pool <- stats::pnorm(b) - stats::pnorm(a)
    reject <- stats::pnorm(a) + stats::pnorm(b, lower.tail=FALSE)
    mean_centered <- stats::dnorm(b) - stats::dnorm(a) - v*pool
    second_centered <- reject + b*stats::dnorm(b) - a*stats::dnorm(a) + (v*sqrt(pool))^2
    var_w[active] <- pmax(0, second_centered - mean_centered^2)
    fit$full_se^2 + fit$adjustment_se^2 * var_w
}
