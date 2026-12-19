# Stratified delete-one jackknife for the RCT-only GLS treatment contrast.
# h contains baseline terms without an intercept. The companion joint_variance
# is the original empirical first-order variance for use in the GLS moment stack.
rct_gls_jackknife <- function(y, a, h = NULL, level = .95) {
    if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y)) ||
        length(a) != length(y) || !is.null(dim(a)) || !all(a %in% 0:1))
        stop("Supply finite outcomes and binary randomized assignments.")
    if (length(level) != 1L || !is.numeric(level) || !is.finite(level) ||
        level <= 0 || level >= 1) stop("level must lie between zero and one.")
    if (is.null(h)) h <- matrix(numeric(), nrow = length(y), ncol = 0L)
    if (is.numeric(h) && is.null(dim(h))) h <- matrix(h, ncol = 1L)
    h <- as.matrix(h)
    if (!is.numeric(h) || nrow(h) != length(y) || any(!is.finite(h)))
        stop("Supply a finite numeric baseline matrix with one row per participant.")
    n <- c(sum(a == 1L), sum(a == 0L))
    if (min(n) < 2L) stop("Each arm needs at least two participants for deletion refits.")
    p <- ncol(h)
    y <- y - (min(y)/2 + max(y)/2)
    if (p) {
        h <- sweep(h, 2L, h[1L, ], "-")
        scale <- apply(abs(h), 2L, max)
        if (any(scale == 0)) stop("Remove redundant baseline terms, including an intercept.")
        h <- sweep(h, 2L, scale, "/")
    }
    arms <- lapply(c(1L, 0L), function(treatment) {
        xg <- h[a == treatment, , drop = FALSE]
        yg <- y[a == treatment]
        mx <- colMeans(xg)
        my <- mean(yg)
        x <- if (p) sweep(xg, 2L, mx) else xg
        v <- yg - my
        list(mx = mx, my = my, x = x, y = v, xx = crossprod(x), xy = crossprod(x, v))
    })
    balance <- arms[[1L]]$mx - arms[[2L]]$mx
    contrast <- arms[[1L]]$my - arms[[2L]]$my
    slope <- if (p) solve(arms[[1L]]$xx/n[1L]^2 + arms[[2L]]$xx/n[2L]^2,
                          arms[[1L]]$xy/n[1L]^2 + arms[[2L]]$xy/n[2L]^2) else numeric()
    estimate <- contrast - sum(balance * slope)
    joint_variance <- 0
    variance <- 0
    for (g in 1:2) {
        arm <- arms[[g]]
        other <- arms[[3L - g]]
        ng <- n[g]
        no <- n[3L - g]
        sign <- c(1, -1)[g]
        residual <- arm$y - drop(arm$x %*% slope)
        joint_variance <- joint_variance + sum(residual^2)/ng^2
        if (p) {
            # Deleting i changes the arm denominator and removes a centred
            # rank-one outer product from the refitted covariance numerator.
            gram <- arm$xx/(ng - 1)^2 + other$xx/no^2
            rhs <- arm$xy/(ng - 1)^2 + other$xy/no^2
            inverse <- chol2inv(chol(gram))
            base <- drop(inverse %*% rhs)
            projected <- arm$x %*% inverse
            diagonal <- rowSums(projected * arm$x)
            factor <- ng/(ng - 1)^3
            denominator <- 1 - factor * diagonal
            refit <- which(denominator <= sqrt(.Machine$double.eps))
            denominator[refit] <- 1
            e <- arm$y - drop(arm$x %*% base)
            deleted <- contrast - sum(balance * base) - sign * e/(ng - 1) +
                factor * e * (drop(projected %*% balance) - sign * diagonal/(ng - 1)) /
                denominator
            # An almost zero downdate denominator calls for a direct refit.
            for (i in refit) {
                xi <- arm$x[-i, , drop = FALSE]
                yi <- arm$y[-i]
                xi <- sweep(xi, 2L, colMeans(xi))
                yi <- yi - mean(yi)
                gram_i <- crossprod(xi)/(ng - 1)^2 + other$xx/no^2
                rhs_i <- crossprod(xi, yi)/(ng - 1)^2 + other$xy/no^2
                beta_i <- tryCatch(solve(gram_i, rhs_i), error = function(e)
                    stop("Deleting a participant leaves an unidentified baseline adjustment."))
                deleted[i] <- contrast - sign*arm$y[i]/(ng-1) -
                    sum((balance - sign*arm$x[i, ]/(ng-1)) * beta_i)
            }
        } else {
            deleted <- contrast - sign * arm$y/(ng - 1)
        }
        variance <- variance + (ng - 1)/ng * sum((deleted - mean(deleted))^2)
    }
    se <- sqrt(variance)
    half <- if (level < 1e-4) small_gls_halfwidth(se, 0, level) else
        stats::qnorm((1 - level)/2, lower.tail = FALSE) * se
    c(estimate = estimate, se = se, lower = estimate - half, upper = estimate + half,
      halfwidth = half, joint_variance = joint_variance)
}
