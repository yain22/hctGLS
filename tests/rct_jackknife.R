library(hctGLS)

# Independently recompute the covariance and adjustment after every deletion.
a <- rep(c(1, 0), c(11, 7))
i <- seq_along(a)
h <- cbind(x = sin(i * 1.3), w = cos(i * .7))
y <- a + h[, 1] - h[, 2] + sin(i * 2.2)
fit <- rct_gls_jackknife(y, a, h)
full <- gls_fit(trial_moments(y, a, h), method = "trial")
deleted <- vapply(seq_along(y), function(i) {
    m <- trial_moments(y[-i], a[-i], h[-i, , drop=FALSE])
    gls_fit(m, method = "trial")$estimate
}, numeric(1))
variance <- sum(vapply(split(deleted, a), function(est) {
    (length(est) - 1) / length(est) * sum((est - mean(est))^2)
}, numeric(1)))
stopifnot(abs(fit[["estimate"]] - full$estimate) < 1e-10,
          abs(fit[["joint_variance"]] - full$se^2) < 1e-10,
          abs(fit[["se"]]^2 - variance) < 1e-10,
          abs(fit[["halfwidth"]] - qnorm(.975) * sqrt(variance)) < 1e-10)

# With no baseline terms the variance is the independent-arm difference-in-means variance.
unadjusted <- rct_gls_jackknife(y, a)
arm_variance <- sum(vapply(split(y, a), function(z) var(z)/length(z), numeric(1)))
stopifnot(abs(unadjusted[["se"]]^2 - arm_variance) < 1e-10)
tiny <- rct_gls_jackknife(y, a, level = 1e-20)
stopifnot(abs(tiny[["halfwidth"]] / (1e-20 * tiny[["se"]]) - sqrt(pi/2)) < 1e-12)
