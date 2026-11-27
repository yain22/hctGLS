nonnegative_number <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0)
        stop(name, " must be a finite nonnegative number")
    x
}

# Direct whitened GLS for a well-conditioned covariance root and scaled design.
# Recovering Q from X[,pivot] = Q R preserves very small measurement rows.
whitened_weights <- function(H, U, target) {
    if (nrow(H) < ncol(H)) return(NULL)
    X <- forwardsolve(t(U), H)
    scales <- apply(abs(X), 2L, max)
    if (any(!is.finite(scales)) || any(scales == 0)) return(NULL)
    X <- sweep(X, 2L, scales, "/")
    design <- qr(X, LAPACK=TRUE)
    R <- qr.R(design)
    if (rcond(R) <= .Machine$double.eps^.25) return(NULL)
    Q <- t(forwardsolve(t(R), t(X[, design$pivot, drop=FALSE])))
    rhs <- sweep(target, 1L, scales, "/")[design$pivot, , drop=FALSE]
    backsolve(U, Q %*% forwardsolve(t(R), rhs))
}

# Minimize ||U w|| subject to H'w = target, optionally fixing one coordinate.
# For a very wide range of precisions, impose calibration in original units
# and minimize the variance over the remaining free directions.
calibrated_weights <- function(H, U, target, fixed=integer(), value=NULL, saturated=NULL) {
    available <- setdiff(seq_len(nrow(H)), fixed)
    target <- as.matrix(target)
    w <- matrix(0, nrow(H), ncol(target))
    if (length(fixed)) {
        w[fixed, ] <- value
        target <- target - crossprod(H[fixed, , drop=FALSE], w[fixed, , drop=FALSE])
    }
    if (rcond(U) > .Machine$double.eps^.25) {
        if (length(fixed)) {
            # Complete the square in the marginal covariance of the free rows.
            Ua <- U[, available, drop=FALSE]
            root <- chol(crossprod(Ua))
            shift <- backsolve(root, forwardsolve(t(root),
                crossprod(Ua, U[, fixed, drop=FALSE] %*% w[fixed, , drop=FALSE])))
            Ha <- H[available, , drop=FALSE]
            direct <- whitened_weights(Ha, root, target+crossprod(Ha, shift))
            if (!is.null(direct)) {
                w[available, ] <- direct-shift
                return(w)
            }
        } else {
            direct <- whitened_weights(H, U, target)
            if (!is.null(direct)) return(direct)
        }
    }
    if (!is.null(saturated)) return(as.matrix(saturated))
    if (length(available) < ncol(H)) return(NULL)
    scales <- apply(abs(H[available, , drop=FALSE]), 2L, max)
    if (any(scales == 0)) return(NULL)
    A <- sweep(H, 2L, scales, "/")
    remaining <- A[available, , drop=FALSE]
    strength <- apply(abs(remaining), 1L, max)
    remaining <- sweep(remaining, 1L, ifelse(strength > 0, strength, 1), "/")
    sd <- apply(U[, available, drop=FALSE], 2L, function(x) norm(as.matrix(x), "F"))
    anchors <- integer()
    for (k in seq_len(ncol(H))) {
        # Choose the most precise direction left after projecting off all
        # previous pivots. A nearly parallel row adds little information.
        size <- sqrt(rowSums(remaining^2))
        priority <- log(size)+log(strength)-log(sd)
        priority[size <= 1e-7] <- -Inf
        i <- which.max(priority)
        if (!is.finite(priority[i])) return(NULL)
        anchors <- c(anchors, available[i])
        axis <- remaining[i, ]/size[i]
        remaining <- remaining - tcrossprod(drop(remaining %*% axis), axis)
        remaining[i, ] <- 0
    }
    target <- sweep(target, 1L, scales, "/")
    anchor_design <- t(A[anchors, , drop=FALSE])
    w[anchors, ] <- solve(anchor_design, target, tol=0)
    free <- setdiff(available, anchors)
    if (length(free)) {
        N <- matrix(0, nrow(H), length(free))
        N[free, ] <- diag(length(free))
        N[anchors, ] <- -solve(anchor_design, t(A[free, , drop=FALSE]), tol=0)
        UN <- U %*% N
        units <- apply(abs(UN), 2L, max)
        fit <- qr(sweep(UN, 2L, units, "/"), tol=0)
        w[free, ] <- sweep(qr.coef(fit, -U %*% w), 1L, units, "/")
        w[anchors, ] <- solve(anchor_design, target -
            crossprod(A[free, , drop=FALSE], w[free, , drop=FALSE]), tol=0)
    }
    w
}

# Fix the external coordinate at zero for the free-gap trial contrast and
# at 1/b[j] for the gap itself, then minimize each variance under calibration.
single_gap <- function(H, V, U, f, b, j) {
    keep <- seq_len(nrow(H)) != j
    if (sum(keep) < ncol(H)) return(NULL)
    if (sum(keep) == ncol(H)) {
        # For a saturated trial stack, calibration alone determines both
        # contrasts. Solving in the original units avoids whitening roundoff.
        design <- qr(t(H[keep, , drop=FALSE]))
        if (design$rank < ncol(H)) return(NULL)
        trial <- d <- numeric(length(b))
        trial[keep] <- qr.coef(design, f)
        d[keep] <- -qr.coef(design, H[j, ])/b[j]
        d[j] <- 1/b[j]
        # Every calibrated weight vector lies on trial + c*d. The minimizer
        # is trial - d*cov(trial'Z,D)/var(D). Evaluate each coordinate after
        # cancelling its own term algebraically, so a tiny full weight survives.
        r <- d/max(abs(d))
        # Multiplying the supplied covariance directly retains equal-variance
        # symmetries even if the two controls differ by only one rounding unit.
        vr <- drop(V %*% r)
        variance <- sum(r*vr)
        if (is.finite(variance) && variance > 0) {
            s <- max(abs(d))*sqrt(variance)
            vr <- vr/variance
        } else {
            ur <- U %*% r
            sr <- norm(ur, "F")
            s <- max(abs(d))*sr
            vr <- drop(crossprod(U, ur/sr))/sr
        }
        full <- vapply(seq_along(d), function(i) {
            if (r[i] == 0) trial[i] else sum((trial[i]*r-r[i]*trial)*vr)
        }, numeric(1))
        return(list(trial=trial, d=d, s=s, full=full))
    }
    contrasts <- calibrated_weights(H, U, cbind(f, 0), fixed=j, value=c(0, 1/b[j]))
    if (is.null(contrasts)) return(NULL)
    list(trial=contrasts[, 1], d=contrasts[, 2], s=norm(U %*% contrasts[, 2], "F"))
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
    single <- if (length(active) == 1L) single_gap(H, V, U, f, b, active) else NULL
    identified <- !is.null(single)
    a0 <- drop(calibrated_weights(H, U, f, saturated=single$full))
    if (!length(a0)) stop("H must have full column rank")
    omega <- sum(a0*b)
    if (identified) {
        trial_weights <- single$trial
        d <- single$d
        gap_se <- single$s
    } else if (length(active) > 1L) {
        augmented <- calibrated_weights(cbind(H, b), U, rbind(cbind(f, 0), c(0, 1)))
        identified <- !is.null(augmented)
        if (identified) {
            trial_weights <- augmented[, 1]
            d <- augmented[, 2]
            gap_se <- norm(U %*% d, "F")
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
            design <- qr(forwardsolve(t(U), H))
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
    full <- sum(a0*z)
    estimate <- sum(weights*z)
    if (identified) {
        s <- gap_se
        trial <- sum(trial_weights*z)
        D <- sum(d*z)
        T <- D/s
        if (!is.finite(T)) {
            if (!linear) stop("standardized gap exceeds numerical range")
            # Linear fits do not need the standardized diagnostic.
            T <- NA_real_
            if (!is.finite(D)) D <- NA_real_
        }
        if (linear) {
            if (method == "trial") weights <- trial_weights
            if (method == "fixed" && B > 0) {
                # Compute both fractions directly, including the small one.
                p <- 1/(1+(B/s)^2)
                q <- 1/(1+(s/B)^2)
                weights <- p*a0 + q*trial_weights
            }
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
            if (method == "clip_gap") {
                estimate <- if (abs(D) <= B) trial else if (B <= abs(D)/2)
                    full-omega*sign(D)*B else trial+omega*sign(D)*(abs(D)-B)
            } else if (retained == T) {
                estimate <- full
            } else {
                p <- abs(retained/T)
                q <- if (method %in% c("reml", "threshold_reml"))
                    ((abs(T)-1)/abs(T))*(1+1/abs(T)) else
                    (abs(T)-abs(retained))/abs(T)
                estimate <- if (p == 0 && retained != 0)
                    trial+omega*(s*retained) else p*full+q*trial
            }
            weights <- NULL
            coefficient <- NA_real_
        }
    }
    if (method == "trial" && !identified) trial <- estimate
    structure(list(method=method, estimate=estimate, weights=weights,
                   se=if (linear) sqrt(sum((U %*% weights)^2)) else NA_real_,
                   external_coefficient=coefficient, B=B, D=D, gap_se=s, T=T,
                   trial_estimate=trial, full_estimate=if (is.finite(full)) full else NA_real_,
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
