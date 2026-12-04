# Use a common coding of the prespecified baseline covariates in both sources.
comparator_data <- function(trial, external, covariates, outcome, treatment, treatment_prob) {
    if (!is.data.frame(trial) || !is.data.frame(external) ||
        anyDuplicated(names(trial)) || anyDuplicated(names(external)))
        stop("trial and external must be data frames with distinct column names")
    trial <- as.data.frame(trial)
    external <- as.data.frame(external)
    fields <- c(outcome, treatment, covariates)
    if (!is.character(outcome) || length(outcome) != 1L ||
        !is.character(treatment) || length(treatment) != 1L ||
        !(is.null(covariates) || is.character(covariates)) ||
        anyNA(fields) || any(!nzchar(fields)) || anyDuplicated(fields))
        stop("Supply distinct column names for outcome, treatment and covariates")
    if (!all(fields %in% names(trial)) || !all(c(outcome, covariates) %in% names(external)))
        stop("The outcome and covariates must occur in both sources and treatment in the trial")
    if (!is.numeric(treatment_prob) || !is.null(dim(treatment_prob)) || length(treatment_prob) != 1L ||
        !is.finite(treatment_prob) || treatment_prob <= 0 || treatment_prob >= 1)
        stop("treatment_prob must be the known trial assignment probability in (0, 1)")
    arm <- gao_treatment(trial[[treatment]])
    if (any(tabulate(arm + 1L, 2L) < 2L) || nrow(external) < 2L)
        stop("Each trial arm and the external group must contain at least two observations")
    if (treatment %in% names(external) && !all(external[[treatment]] %in% 0))
        stop("All external observations must be controls")
    rct <- data.frame(Y = numeric_outcomes(trial[[outcome]]), A = arm)
    ext <- data.frame(Y = numeric_outcomes(external[[outcome]]), A = 0L)
    limits <- range(rct$Y, ext$Y)
    origin <- limits[1L] / 2 + limits[2L] / 2
    if (max(abs(limits - origin)) < sqrt(.Machine$double.eps) * abs(origin)) {
        rct$Y <- rct$Y - origin
        ext$Y <- ext$Y - origin
    }
    basis <- character()
    if (length(covariates)) {
        kind <- function(v) {
            if (!is.null(dim(v))) return("unsupported")
            if (is.factor(v) || is.character(v)) return("categorical")
            if (is.numeric(v)) return("numeric")
            if (is.logical(v)) return("logical")
            "unsupported"
        }
        types <- vapply(trial[covariates], kind, character(1))
        if (any(types == "unsupported") || !identical(types, vapply(external[covariates], kind, character(1))))
            stop("Each baseline covariate must have the same numeric, categorical or logical coding in both sources")
        x <- droplevels(rbind(trial[covariates], external[covariates]))
        if (anyNA(x)) stop("Baseline covariates must be complete")
        names(x) <- paste0("x", seq_along(x))
        design <- stats::model.matrix(~ ., data = x)[, -1L, drop = FALSE]
        if (any(!is.finite(design))) stop("Baseline covariates must be finite")
        basis <- paste0("X", seq_len(ncol(design)))
        colnames(design) <- basis
        trial_rows <- seq_len(nrow(rct))
        rct[basis] <- as.data.frame(design[trial_rows, , drop = FALSE])
        ext[basis] <- as.data.frame(design[-trial_rows, , drop = FALSE])
    }
    list(trial = rct, external = ext, basis = basis)
}

# Li et al., Section 2.4, with a pooled control regression and unit variance ratio.
li_aipw <- function(rct, external, basis, e) {
    z <- rbind(cbind(1, as.matrix(rct[basis])), cbind(1, as.matrix(external[basis])))
    y <- c(rct$Y, external$Y)
    n <- nrow(rct)
    source <- c(rep(1L, n), rep(0L, nrow(external)))
    treated <- c(rct$A == 1L, rep(FALSE, nrow(external)))
    fit1 <- stats::lm.fit(z[treated, , drop = FALSE], y[treated])
    fit0 <- stats::lm.fit(z[!treated, , drop = FALSE], y[!treated])
    ps <- stats::glm.fit(z, source, family = stats::binomial(), control = stats::glm.control(maxit = 50L))
    if (!ps$converged || any(!is.finite(c(fit1$coefficients, fit0$coefficients, ps$coefficients))))
        stop("Check the rank of the outcome regressions and convergence of the trial-membership model")
    m1 <- drop(z %*% fit1$coefficients)
    m0 <- drop(z %*% fit0$coefficients)
    raw <- ps$fitted.values
    p <- pmin(1 - 1e-6, pmax(1e-6, raw))
    score <- source * (m1 - m0) + treated / e * (y - m1) -
        (!treated) * p / (1 - e * p) * (y - m0)
    groups <- ifelse(treated, "T", ifelse(source == 1L, "C", "E"))
    se <- sqrt(sum(vapply(split(score, groups), function(x) length(x) * stats::var(x), numeric(1)))) / n
    estimate <- sum(score) / n
    if (!is.finite(estimate) || !is.finite(se)) stop("Nonfinite AIPW estimate or standard error")
    c(estimate = estimate, se = se, halfwidth = stats::qnorm(.975) * se,
      source_p_min = min(raw), source_p_max = max(raw), clipped_count = sum(p != raw))
}

# Gao et al., equation (1) and Remark 1: entropy calibration and a constant variance ratio.
gao_paper_acw <- function(rct, external, basis = "X", e = .5) {
    if (!requireNamespace("nleqslv", quietly = TRUE)) stop("Install the R package nleqslv for ACW")
    xr <- as.matrix(rct[basis])
    xe <- as.matrix(external[basis])
    if (length(basis)) {
        # With an intercept, centring and rescaling preserve the calibration
        # constraints. Solve them in common units in both sources.
        center <- colMeans(xe)
        xr <- sweep(xr, 2L, center)
        xe <- sweep(xe, 2L, center)
        scale <- apply(abs(xe), 2L, max)
        if (any(scale == 0)) stop("The ACW calibration basis must vary in the external controls")
        xr <- sweep(xr, 2L, scale, "/")
        xe <- sweep(xe, 2L, scale, "/")
    }
    zr <- cbind(1, xr)
    ze <- cbind(1, xe)
    a <- gao_treatment(rct$A)
    y <- rct$Y
    ye <- external$Y
    n <- nrow(rct)
    fit0 <- stats::lm.fit(zr[a == 0, , drop = FALSE], y[a == 0])
    fit1 <- stats::lm.fit(zr[a == 1, , drop = FALSE], y[a == 1])
    if (any(!is.finite(c(fit0$coefficients, fit1$coefficients))))
        stop("The ACW outcome regression must have full rank in each trial arm")
    m0r <- drop(zr %*% fit0$coefficients)
    m1r <- drop(zr %*% fit1$coefficients)
    m0e <- drop(ze %*% fit0$coefficients)
    cal <- nleqslv::nleqslv(rep(0, ncol(ze)),
        fn = function(b) drop(crossprod(ze, exp(drop(ze %*% b)))) - colSums(zr),
        jac = function(b) crossprod(ze, ze * exp(drop(ze %*% b))),
        method = "Newton", control = list(maxit = 500, ftol = 1e-10))
    if (cal$termcd > 2 || max(abs(cal$fvec)) > 1e-6)
        stop("ACW entropy calibration failed; check overlap of the baseline covariates")
    qr <- exp(drop(zr %*% cal$x))
    qe <- exp(drop(ze %*% cal$x))
    rr <- mean((y[a == 0] - m0r[a == 0])^2) / mean((ye - m0e)^2)
    if (!is.finite(rr)) stop("ACW requires positive external residual variance")
    trial_score <- m1r - m0r + a * (y - m1r) / e -
        (1 - a) * qr * (y - m0r) / (qr * (1 - e) + rr)
    ext_score <- -rr * qe * (ye - m0e) / (qe * (1 - e) + rr)
    estimate <- (sum(trial_score) + sum(ext_score)) / n
    se <- sqrt(sum((trial_score - mean(trial_score))^2) + sum((ext_score - mean(ext_score))^2)) / n
    if (!is.finite(estimate) || !is.finite(se)) stop("Nonfinite ACW estimate or standard error")
    balance <- crossprod(cbind(1, as.matrix(external[basis])), qe) -
        colSums(cbind(1, as.matrix(rct[basis])))
    data.frame(method = "Gao_paper_ACW", estimate = estimate, se = se, retained = 1,
               variance_ratio = rr, calibration_error = max(abs(balance)))
}

comparator_result <- function(estimate, se, n_external_used) {
    width <- stats::qnorm(.975) * se
    list(estimate = estimate, se = se, lower = estimate - width, upper = estimate + width,
         n_external_used = n_external_used)
}

aipw_fit <- function(trial, external, covariates, outcome = "Y", treatment = "A", treatment_prob = .5) {
    d <- comparator_data(trial, external, covariates, outcome, treatment, treatment_prob)
    fit <- li_aipw(d$trial, d$external, d$basis, treatment_prob)
    c(comparator_result(fit[["estimate"]], fit[["se"]], nrow(external)),
      as.list(fit[c("source_p_min", "source_p_max", "clipped_count")]))
}

acw_fit <- function(trial, external, covariates, outcome = "Y", treatment = "A", treatment_prob = .5) {
    d <- comparator_data(trial, external, covariates, outcome, treatment, treatment_prob)
    fit <- gao_paper_acw(d$trial, d$external, d$basis, treatment_prob)
    c(comparator_result(fit$estimate, fit$se, nrow(external)),
      list(variance_ratio = fit$variance_ratio, calibration_error = fit$calibration_error))
}

adaptive_lasso_fit <- function(trial, external, covariates, outcome = "Y", treatment = "A",
                               treatment_prob = .5) {
    d <- comparator_data(trial, external, covariates, outcome, treatment, treatment_prob)
    fit <- withr::with_preserve_seed(gao_adaptive_fit(d$trial, d$external, d$basis, treatment_prob))
    failed <- grep("termination code: [3-7]|non-0 convergence flag", fit$warnings, value = TRUE)
    if (length(failed))
        stop("Adaptive-lasso calibration failed. Check covariate overlap, scaling and rank. ",
             paste(failed, collapse = "; "))
    c(comparator_result(fit$estimate, fit$se, length(fit$selected)),
      list(selected = fit$selected, warnings = fit$warnings))
}
