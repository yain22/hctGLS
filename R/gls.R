nonnegative_number <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0)
        stop(name, " must be a finite nonnegative number")
    as.numeric(x)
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

# The fixed fit minimizes sampling variance plus the squared worst-case bias.
# Its point estimate requires only the original mean design to be identifiable.
numeric_geometry <- function(z, H, V, U, f, b, B) {
    if (rcond(U) <= .Machine$double.eps^.25) return(NULL)
    # Nearly cancelling products can lose a contrast even with a well-conditioned
    # design. Their absolute sum sets the rounding scale of the weighted contrast.
    cancelled <- function(terms, total) {
        scale <- max(abs(terms))
        if (!is.finite(scale) || !is.finite(total)) return(TRUE)
        scale > 0 && abs(total)/scale <= .Machine$double.eps^.25*sum(abs(terms)/scale)
    }
    summarize <- function(w, trial=FALSE) {
        outcome <- w*z
        estimate <- sum(outcome)
        gap <- w*b
        coefficient <- if (trial) 0 else sum(gap)
        if (cancelled(outcome, estimate) || (!trial && cancelled(gap, coefficient))) return(NULL)
        list(weights=drop(w), estimate=estimate, se=norm(U %*% w, "F"), coefficient=coefficient)
    }
    a0 <- whitened_weights(H, U, as.matrix(f))
    if (is.null(a0)) return(NULL)
    full <- summarize(a0)
    if (is.null(full)) return(NULL)
    fixed <- full
    active <- which(b != 0)
    if (!length(active)) return(list(full=full, fixed=fixed, trial=full))
    if (B > 0) {
        adjusted <- V+tcrossprod(B*b)
        if (any(!is.finite(adjusted))) return(NULL)
        root <- tryCatch(chol(adjusted), error=function(e) NULL)
        if (is.null(root) || rcond(root) <= .Machine$double.eps^.25) return(NULL)
        w <- whitened_weights(H, root, as.matrix(f))
        if (is.null(w)) return(NULL)
        fixed <- summarize(w)
        if (is.null(fixed)) return(NULL)
    }
    if (length(active) == 1L) {
        # The external coordinate is exactly zero for the trial contrast and
        # 1/b[j] for the gap. Complete the square in the remaining coordinates.
        j <- active
        keep <- seq_along(z) != j
        if (sum(keep) < ncol(H)) return(NULL)
        root <- chol(V[keep, keep, drop=FALSE])
        shift <- backsolve(root, forwardsolve(t(root), V[keep, j]/b[j]))
        Ha <- H[keep, , drop=FALSE]
        rhs <- cbind(f, drop(crossprod(Ha, shift))-H[j, ]/b[j])
        free <- whitened_weights(Ha, root, rhs)
        if (is.null(free)) return(NULL)
        wt <- d <- numeric(length(b))
        wt[keep] <- free[, 1]
        d[keep] <- free[, 2]-shift
        d[j] <- 1/b[j]
    } else {
        free <- whitened_weights(cbind(H,b), U, rbind(cbind(f,0),c(0,1)))
        if (is.null(free)) return(NULL)
        wt <- free[, 1]
        d <- free[, 2]
    }
    trial <- summarize(wt, trial=TRUE)
    terms <- d*z
    D <- sum(terms)
    if (is.null(trial) || cancelled(terms,D)) return(NULL)
    list(full=full, fixed=fixed, trial=trial, D=D, s=norm(U %*% d, "F"))
}

# Scale before conversion so a representable standard deviation survives if
# its variance is outside the floating-point range.
rational_sqrt <- function(x) {
    if (x == 0) return(0)
    exponent <- floor((gmp::sizeinbase(gmp::numerator(x), 2) -
                       gmp::sizeinbase(gmp::denominator(x), 2))/2)
    exponent <- max(-1074, min(1023, exponent))
    sqrt(as.numeric(x/gmp::as.bigq(2)^(2*exponent)))*2^exponent
}

# Positive pivots of the successive Schur complements characterize positive
# definiteness, including for an input covariance unresolved by double Cholesky.
exact_positive <- function(V) {
    block <- gmp::as.bigq(V)
    while (nrow(block) > 1L) {
        pivot <- block[1]
        if (pivot <= 0) return(FALSE)
        column <- block[-1L, 1, drop=FALSE]
        block <- block[-1L, -1L, drop=FALSE] - gmp::tcrossprod(column)/pivot
    }
    block[1, 1] > 0
}

# Reduce H'w=f to independent equations. Apply every column elimination
# to f as well: a zero column with a nonzero target is not estimable.
trial_columns <- function(H, f) {
    keep <- integer()
    basis <- list()
    for (j in seq_len(ncol(H))) {
        column <- H[, j, drop=FALSE]
        target <- f[j]
        for (v in basis) {
            scale <- column[v$pivot]
            column <- column-v$column*scale
            target <- target-v$target*scale
        }
        nonzero <- which(column != 0)
        if (!length(nonzero)) {
            if (target != 0) stop("the trial contrast is not estimable")
        } else {
            pivot <- nonzero[1]
            scale <- column[pivot]
            basis[[length(basis)+1L]] <- list(pivot=pivot, column=column/scale, target=target/scale)
            keep <- c(keep, j)
        }
    }
    keep
}

# On unresolved geometries, solve the same equations over the exact rationals
# represented by the input doubles. Removing H from b gives r and J below.
# The fixed-bound update has denominator 1+B^2 J, even when J is exactly zero.
exact_geometry <- function(z, H, V, f, b, B, trial_only=FALSE) {
    product <- gmp::crossprod
    `%*%` <- gmp::`%*%`
    H <- gmp::as.bigq(H)
    V <- gmp::as.bigq(V)
    f <- gmp::as.bigq(as.matrix(f))
    b <- gmp::as.bigq(as.matrix(b))
    z <- gmp::as.bigq(as.matrix(z))
    B <- gmp::as.bigq(B)
    if (trial_only) {
        keep <- trial_columns(H, f)
        H <- H[, keep, drop=FALSE]
        f <- f[keep, , drop=FALSE]
    }
    vh <- gmp::solve.bigq(V, H)
    information <- product(H, vh)
    a0 <- tryCatch(vh %*% gmp::solve.bigq(information, f),
                   error=function(e) stop("H must have full column rank"))
    summarize <- function(w) list(weights=as.numeric(w), estimate=as.numeric(product(w,z)),
        se=rational_sqrt(product(w,V %*% w)[1]), coefficient=as.numeric(product(w,b)))
    full <- summarize(a0)
    if (all(b == 0)) return(list(full=full, fixed=full, trial=full))
    omega <- product(a0,b)[1]
    r <- gmp::solve.bigq(V, b)-vh %*% gmp::solve.bigq(information, product(vh,b))
    J <- product(b,r)[1]
    if (J < 0) stop("V must be positive definite for this fit")
    fixed <- if (B == 0 || J == 0) full else
        summarize(a0-r*(omega*B^2/(1+B^2*J)))
    if (J == 0) {
        trial <- if (omega == 0) full else NULL
        return(list(full=full, fixed=fixed, trial=trial))
    }
    d <- r/J
    list(full=full, fixed=fixed, trial=summarize(a0-d*omega),
         D=as.numeric(product(d,z)), s=rational_sqrt(1/J))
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

# Matrix constructors can leave some axis positions blank. Check the labels
# that were actually supplied, including repeated labels at different positions.
agree_coordinates <- function(axes, size, label) {
    seen <- rep("",size)
    for (axis in axes) {
        if (is.null(axis)) next
        if (anyNA(axis)) stop(label," names cannot contain NA")
        present <- nzchar(axis)
        if (any(present & nzchar(seen) & seen != axis)) stop(label," names disagree in order")
        seen[present] <- axis[present]
        if (anyDuplicated(seen[nzchar(seen)])) stop(label," names disagree or are duplicated")
    }
}

gls_fit <- function(z, H=NULL, V=NULL, f=NULL, b=NULL,
                    method=c("full", "trial", "fixed", "reml", "threshold_reml",
                             "l1", "l1_eb", "clip_gap"), B=0, cutoff=1.345) {
    method <- match.arg(method)
    B <- nonnegative_number(B, "B")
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
    precise_z <- attr(z,"mean_precision",exact=TRUE)
    if (!is.null(precise_z) && !identical(as.numeric(z),precise_z$snapshot)) precise_z <- NULL
    if (is.null(b)) b <- c(rep(0, length(z)-1L), 1)
    if (is.null(H) || is.null(V) || is.null(f)) stop("H, V and f are required")
    H <- as.matrix(H)
    if (!is.numeric(H) || nrow(H) != length(z) || !ncol(H) ||
        any(!is.finite(H))) stop("invalid H")
    if (!is.numeric(f) || !is.null(dim(f)) || length(f) != ncol(H) ||
        any(!is.finite(f)) || all(f == 0)) stop("f must be a nonzero finite contrast")
    if (!is.numeric(b) || !is.null(dim(b)) || length(b) != length(z) ||
        any(!is.finite(b))) stop("b must give a finite gap direction for every moment")
    agree_coordinates(list(names(z), rownames(H), rownames(V), colnames(V), names(b)),
                      length(z),"moment coordinate")
    agree_coordinates(list(colnames(H), names(f)), ncol(H),"parameter coordinate")
    preserved <- attr(V, "transport_precision", exact=TRUE)
    if (!is.null(preserved) && !identical(as.numeric(V), preserved$snapshot))
        preserved <- NULL
    V <- covariance_matrix(V, length(z), "V")
    if (nrow(H) < ncol(H) && method != "trial") stop("H must have full column rank")
    U <- if (is.null(preserved)) tryCatch(chol(V), error=function(e) NULL)
    scale <- sqrt(diag(V))
    positive <- all(scale > 0)
    if (!is.null(preserved)) positive <- exact_positive(preserved$exact)
    else if (positive && (is.null(U) || rcond(V/outer(scale,scale)) <= sqrt(.Machine$double.eps)))
        positive <- exact_positive(V)
    if (!positive) {
        used <- which(b != 0)
        if (method == "trial" && length(used) == 1L) {
            keep <- seq_along(z) != used
            if (!any(keep)) stop("the trial contrast is not estimable")
            zk <- z[keep]
            if (!is.null(precise_z))
                attr(zk,"mean_precision") <- list(exact=precise_z$exact[keep],snapshot=as.numeric(zk))
            marginal <- gls_fit(zk, H[keep, , drop=FALSE], V[keep, keep, drop=FALSE],
                                f, rep(0, sum(keep)), method="trial")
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
    bound <- if (method == "fixed") B else 0
    fit <- if (!is.null(U) && is.null(precise_z)) numeric_geometry(z, H, V, U, f, b, bound) else NULL
    if (is.null(fit)) {
        exact_V <- if (is.null(preserved)) V else preserved$exact
        exact_z <- if (is.null(precise_z)) z else precise_z$exact
        fit <- exact_geometry(exact_z, H, exact_V, f, b, bound, method == "trial")
    }
    full <- fit$full
    trial <- fit$trial
    linear <- method %in% c("full", "fixed", "trial")
    s <- D <- T <- retained <- NA_real_
    if (!is.null(fit$s)) {
        s <- fit$s
        D <- fit$D
        T <- D/s
        if (!is.finite(T)) {
            if (!linear) stop("standardized gap exceeds numerical range")
            T <- NA_real_
            if (!is.finite(D)) D <- NA_real_
        }
    }
    if (linear) {
        result <- switch(method, full=full, fixed=fit$fixed, trial=trial)
        if (is.null(result)) stop("the trial contrast is not estimable with a free gap")
        estimate <- result$estimate
        weights <- result$weights
        coefficient <- result$coefficient
        se <- result$se
    } else {
        if (is.null(fit$s)) stop("the gap direction must be identifiable separately from H")
        retained <- switch(method,
            reml=if (abs(T) <= 1) T else 1/T,
            threshold_reml=if (abs(T) <= stats::qnorm(.975)) T else 1/T,
            l1=sign(T)*min(abs(T), nonnegative_number(cutoff, "cutoff")),
            l1_eb=laplace_retained(T),
            clip_gap=sign(T)*max(0, abs(D)-B)/s)
        if (method == "clip_gap") {
            estimate <- if (abs(D) <= B) trial$estimate else if (B <= abs(D)/2)
                full$estimate-full$coefficient*sign(D)*B else
                trial$estimate+full$coefficient*sign(D)*(abs(D)-B)
        } else if (retained == T) {
            estimate <- full$estimate
        } else {
            p <- abs(retained/T)
            q <- if (method %in% c("reml", "threshold_reml"))
                ((abs(T)-1)/abs(T))*(1+1/abs(T)) else
                (abs(T)-abs(retained))/abs(T)
            estimate <- if (p == 0 && retained != 0)
                trial$estimate+full$coefficient*(s*retained) else p*full$estimate+q*trial$estimate
        }
        weights <- NULL
        se <- coefficient <- NA_real_
    }
    structure(list(method=method, estimate=estimate, weights=weights, se=se,
                   external_coefficient=coefficient, B=B, D=D, gap_se=s, T=T,
                   trial_estimate=if (is.null(trial)) NA_real_ else trial$estimate,
                   full_estimate=if (is.finite(full$estimate)) full$estimate else NA_real_,
                   full_se=full$se, full_external_coefficient=full$coefficient,
                   retained=retained), class="hct_gls")
}

# A tiny central probability can disappear when subtracted from one, or
# when computing the half-width as a bias plus a nearly opposite offset.
small_gls_halfwidth <- function(se, bias, level) {
    if (se == 0) return(bias)
    u <- bias / se
    # For u >= 40 the omitted tail is smaller than any positive double.
    if (u >= 40) return(bias + se * stats::qnorm(level))
    # Invert P(|Z+u| <= h) = 2 phi(u) h {1 + (u^2 - 1) h^2/6 + ...}.
    # The next relative term is O(((1+u)*h)^4).
    h <- level / (2 * stats::dnorm(u))
    if ((1 + u) * h < 1e-4)
        return(se * h * (1 + (1 - u^2) * h^2 / 6))
    log_mass <- function(h) {
        a <- stats::pnorm(h - u, log.p = TRUE)
        b <- stats::pnorm(-h - u, log.p = TRUE)
        a + log(-expm1(b - a)) - log(level)
    }
    se * stats::uniroot(log_mass, c(0, u + 1), f.lower = -Inf, tol = 1e-15)$root
}

fixed_interval <- function(fit, B=fit$B, level=0.95) {
    if (!inherits(fit, "hct_gls") || is.null(fit$weights))
        stop("fixed_interval requires a fixed linear GLS fit")
    B <- nonnegative_number(B, "B")
    if (!is.numeric(level) || length(level) != 1L ||
        !is.finite(level) || level <= 0 || level >= 1) stop("level must lie in (0, 1)")
    level <- as.numeric(level)
    bias <- B*abs(fit$external_coefficient)
    se <- fit$se
    if (!is.finite(se) || se <= 0) stop("fixed_interval requires a finite, positive standard error")
    if (!is.finite(bias)) stop("the bias allowance exceeds numeric range")
    u <- bias/se
    upper <- stats::qnorm((1-level)/2, lower.tail=FALSE)
    if (level < 1e-4) {
        half <- small_gls_halfwidth(se, bias, level)
    } else if (u == 0) {
        half <- upper * se
    } else {
        lower <- stats::qnorm(level)
        coverage <- function(v) stats::pnorm(v) - stats::pnorm(-v-2*u) - level
        if (level > .9999)
            coverage <- function(v) (1 - level) - stats::pnorm(-v) - stats::pnorm(-v-2*u)
        if (coverage(lower) >= 0) offset <- lower else if (coverage(upper) <= 0)
            offset <- upper else
                offset <- stats::uniroot(coverage, c(lower, upper), tol=1e-12)$root
        half <- bias + offset*se
    }
    c(estimate=fit$estimate, lower=fit$estimate-half, upper=fit$estimate+half,
      se=se, critical=half/se, max_bias=bias, halfwidth=half)
}
