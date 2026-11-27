nonnegative_number <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0)
        stop(name, " must be a finite nonnegative number")
    x
}

# Return the retained Laplace contribution rather than the rate when the latter
# is unidentifiable numerically near its infinite boundary.
laplace_retained <- function(t) {
    x <- abs(t)
    if (x <= 1) return(t)
    log_density <- function(c, ct) {
        l <- -ct + stats::pnorm(x-c, log.p=TRUE)
        u <-  ct + stats::pnorm(-x-c, log.p=TRUE)
        top <- max(l, u)
        log(c) + c*c/2 + top + log1p(exp(min(l, u)-top))
    }
    if (x >= 10) {
        # Optimize the scaled rate v = c*x; its maximizer lies in [0.1,8].
        # This avoids imposing a nonzero rate floor as x grows.
        v <- stats::optimize(function(v) log_density(v/x, v), c(0.1, 8),
                             maximum=TRUE, tol=1e-10)$maximum
        return(sign(t) * v / x)
    }
    # The normal-Laplace marginal is unimodal in the rate for x>1.
    # Rates >=x all retain the entire discrepancy, so x is an effective endpoint.
    objective <- function(log_rate) {
        c <- exp(log_rate)
        log_density(c, c*x)
    }
    opt <- stats::optimize(objective, c(log(1e-7), log(x)),
                           maximum=TRUE, tol=1e-10)
    retained <- if (objective(log(x)) >= opt$objective) x else exp(opt$maximum)
    sign(t) * min(retained, x)
}

gls_fit <- function(z, H=NULL, V=NULL, f=NULL, b=NULL,
                    method=c("full", "trial", "fixed", "reml", "threshold_reml",
                             "l1", "l1_eb", "clip_gap"), B=0, cutoff=1.345) {
    method <- match.arg(method)
    nonnegative_number(B, "B")
    if (B != 0 && !method %in% c("fixed", "clip_gap"))
        stop("B controls the point fit only for methods fixed and clip_gap")
    if (is.list(z)) {
        if (!all(vapply(list(H, V, f, b), is.null, logical(1))))
            stop("supply either a moment list or individual moment arguments")
        moments <- z
        z <- moments[["Z"]]; H <- moments[["H"]]; V <- moments[["V"]]
        f <- moments[["f"]]; b <- moments[["b"]]
    }
    if (!is.numeric(z) || !is.null(dim(z)) || !length(z) || any(!is.finite(z)))
        stop("z must be a nonempty finite moment vector")
    if (is.null(b)) b <- c(rep(0, length(z)-1L), 1)
    if (is.null(H) || is.null(V) || is.null(f)) stop("H, V and f are required")
    H <- as.matrix(H)
    if (!is.numeric(H) || nrow(H) != length(z) || !ncol(H) ||
        any(!is.finite(H))) stop("invalid H")
    if (!is.numeric(f) || !is.null(dim(f)) || length(f) != ncol(H) ||
        any(!is.finite(f)) || all(f == 0)) stop("f must be a nonzero finite contrast")
    if (!is.numeric(b) || !is.null(dim(b)) || length(b) != length(z) ||
        any(!is.finite(b))) stop("b must give a finite gap direction for every moment")
    V <- covariance_matrix(V, length(z), "V")
    if (qr(H)$rank < ncol(H)) stop("H must have full column rank")
    U <- tryCatch(chol(V), error=function(e) NULL)
    if (is.null(U)) {
        used <- which(b != 0)
        if (method == "trial" && length(used) == 1L) {
            keep <- seq_along(z) != used
            marginal <- gls_fit(z[keep], H[keep, , drop=FALSE], V[keep, keep, drop=FALSE],
                                f, rep(0, sum(keep)), method="full")
            weights <- numeric(length(z))
            weights[keep] <- marginal$weights
            marginal$method <- "trial"
            marginal$weights <- weights
            marginal$trial_estimate <- marginal$estimate
            marginal$full_estimate <- marginal$full_se <- marginal$full_external_coefficient <- NA_real_
            return(marginal)
        }
        stop("V must be positive definite for this fit")
    }
    X <- forwardsolve(t(U), H)
    design <- qr(X)
    if (design$rank < ncol(H)) stop("H must have full column rank")
    aw <- drop(qr.Q(design) %*% forwardsolve(t(qr.R(design)), f[design$pivot]))
    a0 <- drop(backsolve(U, aw))
    omega <- sum(a0*b)
    bw <- drop(forwardsolve(t(U), b))
    res <- qr.resid(design, bw)
    norm_res <- sqrt(sum(res^2))
    identified <- norm_res > 1e-10 * sqrt(sum(bw^2))
    linear <- method %in% c("full", "trial", "fixed")
    if (!identified && !method %in% c("full", "fixed") &&
        !(method == "trial" && all(b == 0)))
        stop("the gap direction must be identifiable separately from H")
    if (!identified && method == "fixed" && B > 0) {
        # Also handles nearly collinear directions without treating them as exact.
        A <- chol(V + tcrossprod(B*b))
        Q <- qr(forwardsolve(t(A), H))
        aq <- qr.Q(Q) %*% forwardsolve(t(qr.R(Q)), f[Q$pivot])
        weights <- drop(backsolve(A, aq))
    } else {
        weights <- a0
    }
    D <- T <- s <- trial <- retained <- NA_real_
    estimate <- sum(weights*z)
    coefficient <- sum(weights*b)
    if (identified) {
        s <- 1/norm_res
        dw <- (res/norm_res) * s
        d <- drop(backsolve(U, dw))
        trial_weights <- a0-omega*d
        trial <- sum(trial_weights*z)
        D <- sum(d*z)
        T <- D/s
        if (!is.finite(T)) stop("standardized gap exceeds numerical range")
        if (linear) {
            if (method == "trial") weights <- trial_weights
            if (method == "fixed" && B > 0)
                weights <- a0 - omega*d / (1 + (s/B)^2)
            coefficient <- switch(method, full=omega, trial=0,
                                  fixed=if (B == 0) omega else omega/(1+(B/s)^2))
            estimate <- sum(weights*z)
        } else {
            retained <- switch(method,
                reml=if (abs(T) <= 1) T else 1/T,
                threshold_reml=if (abs(T) <= stats::qnorm(.975)) T else 1/T,
                l1=sign(T)*min(abs(T), nonnegative_number(cutoff, "cutoff")),
                l1_eb=laplace_retained(T),
                clip_gap=sign(T)*max(0, abs(D)-B)/s)
            estimate <- if (method == "clip_gap" && abs(D) > B)
                sum(a0*z)-omega*sign(D)*B else trial+omega*s*retained
            weights <- NULL
            coefficient <- NA_real_
        }
    }
    if (method == "trial" && !identified) trial <- estimate
    structure(list(method=method, estimate=estimate, weights=weights,
                   se=if (linear) sqrt(sum((U %*% weights)^2)) else NA_real_,
                   external_coefficient=coefficient, B=B, D=D, gap_se=s, T=T,
                   trial_estimate=trial, full_estimate=sum(a0*z),
                   full_se=sqrt(sum(aw^2)), full_external_coefficient=omega,
                   retained=retained), class="hct_gls")
}

fixed_interval <- function(fit, B=fit$B, level=0.95) {
    if (!inherits(fit, "hct_gls") || is.null(fit$weights))
        stop("fixed_interval requires a fixed linear GLS fit")
    nonnegative_number(B, "B")
    if (!is.numeric(level) || length(level) != 1L ||
        !is.finite(level) || level <= 0 || level >= 1) stop("level must lie in (0, 1)")
    bias <- B*abs(fit$external_coefficient)
    se <- fit$se
    if (!is.finite(se) || se <= 0 || !is.finite(bias)) stop("invalid standard error or bias bound")
    u <- bias/se
    upper <- stats::qnorm((1-level)/2, lower.tail=FALSE)
    if (u == 0) {
        offset <- upper
    } else {
        lower <- stats::qnorm(level)
        coverage <- function(v) stats::pnorm(v) - stats::pnorm(-v-2*u) - level
        if (coverage(lower) >= 0) offset <- lower else if (coverage(upper) <= 0)
            offset <- upper else
                offset <- stats::uniroot(coverage, c(lower, upper), tol=1e-12)$root
    }
    half <- bias + offset*se
    c(estimate=fit$estimate, lower=fit$estimate-half, upper=fit$estimate+half,
      se=se, critical=half/se, max_bias=bias, halfwidth=half)
}
