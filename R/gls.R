nonnegative_number <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0)
        stop(name, " must be a finite nonnegative number")
    x
}

# Contrast weights in whitened coordinates, for a full-rank QR design.
qr_contrast <- function(design, contrast) {
    drop(qr.Q(design) %*% forwardsolve(t(qr.R(design)), contrast[design$pivot]))
}

# Separate the trial block first when a single released coordinate carries the
# gap. Its conditional innovation and the trial regression give the BLUE of
# the gap, even when the external measurement is much more precise than the trial.
single_gap <- function(H, V, f, b, j) {
    keep <- seq_len(nrow(H)) != j
    if (sum(keep) < ncol(H)) return(NULL)
    order <- c(which(keep), j)
    joint <- chol(V[order, order, drop=FALSE])
    n <- sum(keep)
    U <- joint[seq_len(n), seq_len(n), drop=FALSE]
    X <- forwardsolve(t(U), H[keep, , drop=FALSE])
    design <- qr(X)
    if (design$rank < ncol(H)) return(NULL)
    a <- qr_contrast(design, f)
    cross <- joint[seq_len(n), n+1L]
    h <- H[j, ] - drop(crossprod(X, cross))
    adjustment <- qr_contrast(design, h)
    gap_sd <- sqrt(joint[n+1L, n+1L]^2 + sum(adjustment^2))
    d <- trial <- numeric(length(b))
    trial[keep] <- backsolve(U, a)
    d[keep] <- -backsolve(U, cross + adjustment) / b[j]
    d[j] <- 1/b[j]
    omega <- sum(a * (adjustment/gap_sd)) * (b[j]/gap_sd)
    list(trial=trial, d=d, s=gap_sd/abs(b[j]), omega=omega)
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
    active <- which(b != 0)
    single <- if (length(active) == 1L) single_gap(H, V, f, b, active) else NULL
    identified <- !is.null(single)
    if (identified) {
        trial_weights <- single$trial
        d <- single$d
        gap_se <- single$s
        omega <- single$omega
        a0 <- trial_weights + omega*d
    } else {
        X <- forwardsolve(t(U), H)
        design <- qr(X)
        if (design$rank < ncol(H)) stop("H must have full column rank")
        a0 <- drop(backsolve(U, qr_contrast(design, f)))
        omega <- sum(a0*b)
        bw <- drop(forwardsolve(t(U), b))
        res <- qr.resid(design, bw)
        norm_res <- sqrt(sum(res^2))
        identified <- norm_res > 1e-10 * sqrt(sum(bw^2))
        if (identified) {
            gap_se <- 1/norm_res
            d <- drop(backsolve(U, (res/norm_res) * gap_se))
            trial_weights <- a0-omega*d
        }
    }
    linear <- method %in% c("full", "trial", "fixed")
    if (!identified && !method %in% c("full", "fixed") &&
        !(method == "trial" && all(b == 0)))
        stop("the gap direction must be identifiable separately from H")
    weights <- a0
    coefficient <- omega
    if (!identified && method == "fixed" && B > 0 && any(b != 0)) {
        # A component H*c has constant inner product f'c with all calibrated
        # weights. Subtract it before residualization to resolve a tiny departure,
        # without forming V+B^2*b*b' or mistaking roundoff for an estimable gap.
        anchor <- qr(t(H))$pivot[seq_len(ncol(H))]
        component <- qr.coef(qr(H[anchor, , drop=FALSE], tol=0), b[anchor])
        departure <- b - drop(H %*% component)
        rounding <- ncol(H)*.Machine$double.eps *
            (abs(b) + drop(abs(H) %*% abs(component)))
        if (any(abs(departure) > rounding)) {
            res <- qr.resid(design, forwardsolve(t(U), departure))
            norm_res <- sqrt(sum(res^2))
            if (norm_res > 0) {
                gain <- 1/(1+(1/(B*norm_res))^2)
                weights <- a0 - omega * backsolve(U, res/norm_res) * (gain/norm_res)
                coefficient <- omega/(1+(B*norm_res)^2)
            }
        }
    }
    D <- T <- s <- trial <- retained <- NA_real_
    estimate <- sum(weights*z)
    if (identified) {
        s <- gap_se
        trial <- sum(trial_weights*z)
        D <- sum(d*z)
        T <- D/s
        if (!is.finite(T)) stop("standardized gap exceeds numerical range")
        if (linear) {
            if (method == "trial") weights <- trial_weights
            if (method == "fixed" && B > 0)
                weights <- trial_weights + (omega / (1 + (B/s)^2))*d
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
                   full_se=sqrt(sum((U %*% a0)^2)), full_external_coefficient=omega,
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
