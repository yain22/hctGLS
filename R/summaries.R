# Basis columns exclude the intercept in both data sources.
basis_matrix <- function(h, n) {
    if (is.null(h)) return(matrix(numeric(), n, 0L))
    h <- as.matrix(h)
    if (!is.numeric(h) || nrow(h) != n || any(!is.finite(h)))
        stop("h must have one finite numeric row per outcome")
    if (ncol(h) && is.null(colnames(h))) colnames(h) <- paste0("h", seq_len(ncol(h)))
    if (anyNA(colnames(h)) || any(!nzchar(colnames(h))) || anyDuplicated(colnames(h)))
        stop("h column names must be complete and distinct, or omitted")
    h
}

# A missing axis is positional. Once an axis identifies terms, verify its order.
coordinate_names <- function(actual, expected, label, intercept=FALSE) {
    if (is.null(actual) || (!anyNA(actual) && all(actual == ""))) return(expected)
    if (intercept && tolower(actual[1L]) %in%
        c("", "1", "(intercept)", "intercept", "const", "constant", "alpha", "beta0"))
        actual[1L] <- "(Intercept)"
    if (anyNA(actual) || any(!nzchar(actual)) || anyDuplicated(actual))
        stop(label, " names must be complete and distinct, or omitted")
    if (intercept && actual[1L] != "(Intercept)")
        stop(label, " must name the intercept first")
    if (!is.null(expected) && !identical(unname(actual), unname(expected)))
        stop(label, " names do not match the required term order: ",
             paste(expected, collapse=", "))
    unname(actual)
}

stable_dot <- function(x, y) {
    products <- x*y
    estimate <- sum(products)
    magnitude <- sum(abs(products))
    if (!is.finite(magnitude) || (magnitude > 0 &&
        abs(estimate) <= sqrt(.Machine$double.eps)*magnitude))
        estimate <- as.numeric(gmp::crossprod(gmp::as.bigq(as.matrix(x)),
                                             gmp::as.bigq(as.matrix(y))))
    estimate
}

# Propagate a linearized scalar through the joint trial/coefficient covariance.
transport_covariance <- function(joint, gradient, trial_size, correction) {
    trial_rows <- seq_len(trial_size)
    image <- drop(joint %*% gradient)
    cross <- image[trial_rows]
    variance <- sum(gradient * image)
    absolute <- drop(abs(joint) %*% abs(gradient))
    terms <- c(absolute[trial_rows], sum(abs(gradient) * absolute))
    values <- c(cross, variance)
    if (any(correction != 0) || any(!is.finite(terms)) || any(!is.finite(values)) ||
        any(terms > 0 & abs(values) <= sqrt(.Machine$double.eps) * terms)) {
        # Exact products of the input doubles retain small residual covariances,
        # including those formed by cancellation between the two source blocks.
        g <- gmp::as.bigq(as.matrix(gradient)) + gmp::as.bigq(as.matrix(correction))
        image <- gmp::`%*%`(gmp::as.bigq(joint), g)
        cross <- as.numeric(image[trial_rows, , drop=FALSE])
        variance <- as.numeric(gmp::crossprod(g, image))
    }
    if (!is.finite(variance) || any(!is.finite(cross)) || variance < 0)
        stop("the joint covariance gives an invalid transported covariance")
    list(cross=cross, variance=variance)
}

# When a column varies little around a large location, form differences to an
# observed reference first. Keep any part of the empirical mean lost on rounding.
sample_location <- function(x) {
  location <- colMeans(x)
  centred <- sweep(x, 2L, location)
  correction <- numeric(ncol(x))
  if (ncol(x)) {
    width <- apply(abs(centred), 2L, max)
    for (j in which(width > 0 & width < sqrt(.Machine$double.eps)*abs(location))) {
      origin <- x[1L,j]
      delta <- x[,j]-origin
      average <- mean(delta)
      centred[,j] <- delta-average
      correction[j] <- (origin-location[j])+average
    }
  }
  list(mean=location, centred=centred, correction=correction)
}

numeric_outcomes <- function(y) {
    if (!is.numeric(y) || !is.null(dim(y)) || !length(y) || any(!is.finite(y)))
        stop("y must be a nonempty finite numeric vector")
    as.numeric(y)
}

covariance_matrix <- function(x, n, label) {
    x <- as.matrix(x)
    if (!is.numeric(x) || !identical(dim(x), c(as.integer(n), as.integer(n))) ||
        any(!is.finite(x))) stop(label, " has invalid dimensions or values")
    variance <- diag(x)
    if (any(variance < 0)) stop(label, " must have nonnegative variances")
    positive <- variance > 0
    if (any(x[!positive, ] != 0) || any(x[, !positive] != 0))
        stop(label, " must have zero covariance for a zero-variance entry")
    if (any(positive)) {
        scale <- sqrt(variance[positive])
        correlation <- x[positive, positive, drop=FALSE]/outer(scale, scale)
        tol <- 100 * .Machine$double.eps * n
        if (any(!is.finite(correlation)) || any(abs(correlation) > 1+tol))
            stop(label, " must be positive semidefinite")
        if (max(abs(correlation-t(correlation))) > tol) stop(label, " must be symmetric")
        correlation <- (correlation+t(correlation))/2
        if (min(eigen(correlation, symmetric=TRUE, only.values=TRUE)$values) < -tol)
            stop(label, " must be positive semidefinite")
    }
    lower <- lower.tri(x)
    x[lower] <- x[lower]+(t(x)[lower]-x[lower])/2
    x[upper.tri(x)] <- t(x)[upper.tri(x)]
    x
}

external_regression <- function(y, h=NULL, inclusion_prob=NULL,
                                variance=c("sandwich", "finite_frame")) {
    variance <- match.arg(variance)
    y <- numeric_outcomes(y)
    h <- basis_matrix(h, length(y))
    z <- cbind(1, h)
    colnames(z) <- c("(Intercept)", colnames(h))
    if (is.null(inclusion_prob)) {
        if (variance == "finite_frame")
            stop("finite_frame requires the actual independent Poisson inclusion probabilities")
        inclusion_prob <- rep(1, length(y))
    }
    if (!is.numeric(inclusion_prob) || !is.null(dim(inclusion_prob)) ||
        length(inclusion_prob) != length(y) || any(!is.finite(inclusion_prob)) ||
        any(inclusion_prob <= 0 | inclusion_prob > 1))
        stop("inclusion_prob must give one probability in (0, 1] per external record")

    weights <- min(inclusion_prob) / inclusion_prob
    # A change of measurement units must not change the rank or the fitted
    # values. Work in column-scaled coordinates for both QR solves.
    scales <- apply(abs(z), 2L, max)
    if (any(scales == 0)) stop("external regression basis is rank deficient")
    design <- sweep(z, 2L, scales, "/")
    weighted_design <- sqrt(weights) * design
    decomp <- qr(weighted_design)
    if (decomp$rank < ncol(z))
        stop("external regression basis is numerically rank deficient; ",
             "check for redundant terms or centre covariates in both sources")
    origin <- min(y)/2 + max(y)/2
    response <- y - origin
    coef <- qr.coef(decomp, sqrt(weights) * response)
    R <- qr.R(decomp)[, order(decomp$pivot), drop=FALSE]
    residual <- response - drop(design %*% coef)
    scores <- design * (weights * residual)
    if (variance == "finite_frame") scores <- scores * sqrt(1 - inclusion_prob)
    influence <- t(solve(R, solve(t(R), t(scores))))
    influence <- sweep(influence, 2L, scales, "/")
    Vgamma <- crossprod(influence)
    gamma <- coef / scales
    gamma[1L] <- origin + coef[1L]
    if (any(!is.finite(gamma)) || any(!is.finite(Vgamma)))
        stop("external regression coefficients or their covariance exceed numeric range; ",
             "rescale the terms in both sources")
    dimnames(Vgamma) <- list(colnames(z), colnames(z))
    names(gamma) <- colnames(z)
    # At a large common outcome origin the intercept can round before the
    # trial contrast is formed. Keep its two summands for standardization.
    if (any(response != 0) && max(abs(response)) < sqrt(.Machine$double.eps) * abs(origin))
        attr(gamma, "intercept_precision") <- list(
            exact=gmp::as.bigq(origin) + gmp::as.bigq(coef[1L]), snapshot=unname(gamma[1L]))
    list(gamma=gamma, Vgamma=Vgamma, basis=colnames(h), variance=variance)
}

trial_moments <- function(y, a, h=NULL, external=NULL, trial_cov=NULL, cross_cov=NULL,
                          arm_divisor=c("empirical", "unbiased")) {
    arm_divisor <- match.arg(arm_divisor)
    y <- numeric_outcomes(y)
    if (!(is.numeric(a) || is.logical(a)) || !is.null(dim(a)) ||
        length(a) != length(y) || anyNA(a) || any(!a %in% c(0, 1)) ||
        !all(c(0, 1) %in% a)) stop("a must identify both randomized arms using 0 and 1")
    named_basis <- !is.null(colnames(h))
    h <- basis_matrix(h, length(y))
    p <- ncol(h)
    trial <- cbind(h, Y=y)
    treated <- trial[a == 1, , drop=FALSE]
    control <- trial[a == 0, , drop=FALSE]
    nT <- nrow(treated)
    nC <- nrow(control)
    stats_T <- sample_location(treated)
    stats_C <- sample_location(control)
    W <- c(stats_T$mean, stats_C$mean)
    correction_W <- c(stats_T$correction,stats_C$correction)
    names(W) <- make.unique(c(paste0("T.", colnames(trial)), paste0("C.", colnames(trial))))
    indices <- seq_len(p + 1L)
    size <- length(W)
    if (is.null(trial_cov)) {
        if (min(nT, nC) < 2) stop("need at least two records per arm or a supplied trial_cov")
        arm_cov <- function(centred) {
            n <- as.double(nrow(centred))
            crossprod(centred) /
                (n * (n - as.integer(arm_divisor == "unbiased")))
        }
        trial_cov <- matrix(0, size, size)
        trial_cov[indices, indices] <- arm_cov(stats_T$centred)
        trial_cov[indices + p + 1L, indices + p + 1L] <- arm_cov(stats_C$centred)
    } else {
        trial_cov <- covariance_matrix(trial_cov, size, "trial_cov")
        coordinate_names(rownames(trial_cov), names(W), "trial_cov row")
        coordinate_names(colnames(trial_cov), names(W), "trial_cov column")
    }

    H <- matrix(0, size, p + 2L,
                dimnames=list(names(W), make.unique(c(colnames(h), "mu1", "mu0"))))
    if (p) {
        H[seq_len(p), seq_len(p)] <- diag(p)
        H[p + 1L + seq_len(p), seq_len(p)] <- diag(p)
    }
    H[p + 1L, p + 1L] <- 1
    H[size, p + 2L] <- 1
    if (is.null(external)) {
        if (!is.null(cross_cov)) stop("cross_cov requires an external summary")
        dimnames(trial_cov) <- list(names(W), names(W))
        if (any(correction_W != 0))
            attr(W,"mean_precision") <- list(exact=gmp::as.bigq(W)+gmp::as.bigq(correction_W),
                                             snapshot=as.numeric(W))
        return(list(Z=W, H=H, V=trial_cov, f=c(rep(0, p), 1, -1), b=rep(0, size)))
    }
    if (!is.list(external)) stop("external must contain gamma and Vgamma")
    gamma <- external[["gamma"]]
    if (!is.numeric(gamma) || !is.null(dim(gamma)) || length(gamma) != p + 1L ||
        any(!is.finite(gamma))) stop("external coefficients must match the trial basis")
    if ("basis" %in% names(external) && !identical(external$basis, colnames(h)))
        stop("external and trial basis columns must have matching names and order")
    Vgamma <- covariance_matrix(external[["Vgamma"]], p + 1L, "Vgamma")
    expected <- if (named_basis || "basis" %in% names(external) || !p)
        c("(Intercept)", colnames(h))
    expected <- coordinate_names(names(gamma), expected, "gamma", intercept=TRUE)
    expected <- coordinate_names(rownames(Vgamma), expected, "Vgamma row", intercept=TRUE)
    expected <- coordinate_names(colnames(Vgamma), expected, "Vgamma column", intercept=TRUE)

    if (is.null(cross_cov)) {
        cross_cov <- matrix(0, size, p + 1L)
    } else {
        cross_cov <- as.matrix(cross_cov)
        if (!is.numeric(cross_cov) || !identical(dim(cross_cov), c(size, p + 1L)) ||
            any(!is.finite(cross_cov))) stop("cross_cov must be Cov(W, gamma) in stack order")
        coordinate_names(rownames(cross_cov), names(W), "cross_cov row")
        coordinate_names(colnames(cross_cov), expected, "cross_cov column", intercept=TRUE)
    }
    joint <- rbind(cbind(trial_cov, cross_cov), cbind(t(cross_cov), Vgamma))
    if (any(cross_cov != 0)) covariance_matrix(joint, nrow(joint), "joint covariance of W and gamma")

    r <- nT / (nT + nC)
    pooled <- sample_location(h)
    zbar <- c(1, pooled$mean)
    correction_z <- c(0,pooled$correction)
    d <- c(r * gamma[-1L], 0, (1 - r) * gamma[-1L], 0)
    gradient_correction <- c(numeric(size),correction_z)
    transported <- transport_covariance(joint, c(d,zbar), size, gradient_correction)
    V <- rbind(cbind(trial_cov, transported$cross), c(transported$cross, transported$variance))
    intercept <- attr(gamma, "intercept_precision", exact=TRUE)
    if (!is.null(intercept) && !identical(unname(gamma[1L]),intercept$snapshot)) intercept <- NULL
    if (any(c(correction_z,correction_W) != 0) || !is.null(intercept)) {
        ze <- gmp::as.bigq(as.matrix(zbar))+gmp::as.bigq(as.matrix(correction_z))
        ge <- gmp::as.bigq(as.matrix(gamma))
        if (!is.null(intercept)) ge[1L] <- intercept$exact
        M <- gmp::crossprod(ze,ge)[1L]
        Z <- c(W,external=as.numeric(M))
        attr(Z,"mean_precision") <- list(exact=c(gmp::as.bigq(W)+gmp::as.bigq(correction_W),M),
                                         snapshot=as.numeric(Z))
    } else Z <- c(W, external=stable_dot(zbar, gamma))
    dimnames(V) <- list(names(Z), names(Z))
    scale <- sqrt(diag(V))
    if (all(scale > 0) && rcond(V/outer(scale,scale)) <= sqrt(.Machine$double.eps)) {
        # A small independent variance can disappear when added to the shared
        # trial variance. Keep the unrounded covariance only for a delicate stack.
        g <- gmp::as.bigq(as.matrix(c(d,zbar)))+gmp::as.bigq(as.matrix(gradient_correction))
        image <- gmp::`%*%`(gmp::as.bigq(joint), g)
        precise <- gmp::as.bigq(V)
        last <- size+1L
        rows <- seq_len(size)
        precise[rows,last] <- precise[last,rows] <- image[rows, , drop=FALSE]
        precise[last,last] <- gmp::crossprod(g,image)[1L]
        if (any(precise != gmp::as.bigq(V)))
            attr(V,"transport_precision") <- list(exact=precise, snapshot=as.numeric(V))
    }
    H <- rbind(H, external=H[size, ])
    list(Z=Z, H=H, V=V, f=c(rep(0, p), 1, -1), b=c(rep(0, size), 1))
}
