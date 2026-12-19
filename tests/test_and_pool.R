library(hctGLS)

# Independent three-summary Gaussian calculation with known diagonal covariance.
stack <- list(Z=c(1, 0, .2), H=rbind(c(1,0), c(0,1), c(0,1)),
              V=diag(c(.36,.16,.09)), f=c(1,-1), b=c(0,0,1))
fit <- test_and_pool(stack, diagnostic=TRUE)
stopifnot(identical(fit, test_and_pool(stack, test_level=.50, diagnostic=TRUE)))
intermediate <- stack
intermediate$Z[3] <- .5
stopifnot(!test_and_pool(intermediate)$pooled, test_and_pool(intermediate, test_level=.20)$pooled)
k <- qnorm(.975)
screen <- qnorm(.75)
stopifnot(fit$pooled, abs(fit$T - .4) < 1e-12, abs(fit$estimate - .872) < 1e-12,
          abs(fit$trial_se - sqrt(.52)) < 1e-12,
          abs(fit$selected_interval[2] - fit$estimate - k*fit$full_se) < 1e-12)
stack$Z[3] <- 1.5
rejected <- test_and_pool(stack, diagnostic=TRUE)
stopifnot(!rejected$pooled, abs(rejected$estimate - 1) < 1e-12,
          abs(rejected$critical - fit$critical) < 1e-12,
          abs(rejected$selected_interval[2] - 1 - k*sqrt(.52)) < 1e-12)

# Integrate over the rejection tails directly, independently of the package's
# coverage calculation and analytic formula for the variance.
r <- fit$adjustment_se / fit$full_se
h <- fit$critical
direct <- function(t) {
    g <- function(m) pnorm(h-m) - pnorm(-h-m)
    probability <- pnorm(screen-t)-pnorm(-screen-t)
    tails <- function(fun)
        integrate(fun, -Inf, -screen-t, rel.tol=1e-10)$value +
        integrate(fun, screen-t, Inf, rel.tol=1e-10)$value
    coverage <- probability*g(r*t) + tails(function(v) dnorm(v)*g(r*v))
    first <- tails(function(v) dnorm(v)*(t+v))
    second <- tails(function(v) dnorm(v)*(t+v)^2)
    c(coverage=coverage, variance=fit$full_se^2 + fit$adjustment_se^2*(second-first^2))
}
ts <- c(0, .5, 1.5, 2, 2.5, 3, 4, 8)
integrals <- vapply(ts, direct, numeric(2))
variance <- tap_variance(fit, delta=ts*fit$gap_se)
stopifnot(min(integrals["coverage", ]) >= .95,
          max(abs(variance - integrals["variance", ])) < 1e-10,
          identical(variance, tap_variance(fit, delta=-ts*fit$gap_se)),
          abs(tap_variance(fit, delta=1e300) - fit$trial_se^2) < 1e-12)
null_var <- fit$full_se^2 + fit$adjustment_se^2 * 2*(pnorm(-screen) + screen*dnorm(screen))
stopifnot(abs(tap_variance(fit) - null_var) < 1e-12)

# An identifiable discrepancy can have zero influence on the target contrast.
irrelevant <- stack
irrelevant$f <- c(1,0)
same <- test_and_pool(irrelevant, test_level=.01, level=.9)
stopifnot(abs(same$critical - qnorm(.95)) < 1e-12, abs(tap_variance(same)-.36) < 1e-12)
# Tiny central probabilities lose all precision if subtracted from one.
irrelevant$Z[1] <- 0
tiny <- test_and_pool(irrelevant, level=1e-20, diagnostic=TRUE)
stopifnot(abs(tiny$critical / 1e-20 - sqrt(pi/2)) < 1e-12,
          tiny$halfwidth > 0, diff(tiny$selected_interval) > 0)
rare <- test_and_pool(stack, test_level=.Machine$double.xmin * .Machine$double.eps)
stopifnot(rare$pooled, is.finite(rare$halfwidth), is.finite(tap_variance(rare)))
stopifnot(inherits(try(test_and_pool(stack, test_level=0),silent=TRUE),"try-error"),
          inherits(try(tap_variance(fit, delta=NaN),silent=TRUE),"try-error"))
