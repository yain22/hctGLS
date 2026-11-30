# Check the fixed-bias interval and its limiting trial-only fit on synthetic data.
source("replication/simulation/R/gls_methods.R")
source("replication/simulation/paired/strata_samples.R")

for (alpha in c(.01, .05, .20, .80)) {
    for (se in c(.01, 1, 25)) {
        for (u in c(0, .01, .5, 1, 5, 50)) {
            c <- gls_interval_halfwidth(se, se*u, alpha) / se
            probability <- pnorm(c-u) - pnorm(-c-u)
            stopifnot(abs(probability - (1-alpha)) < 1e-12)
        }
    }
}
stopifnot(gls_interval_halfwidth(0, .3) == .3)

sample <- strata_samples(1)
m <- moment_stack(sample$trials$one_stratum, sample$external, degree=2L)
tr <- sample$trials$one_stratum
h <- cbind(X=tr$X, X2=tr$X2)
ext <- regression_summary(sample$external, degree=2L, design=TRUE)
from_summary <- moment_stack_from_summary(tr$Y,tr$A,h,ext$gamma,ext$Vgamma)
stopifnot(isTRUE(all.equal(from_summary,m,tolerance=1e-14)))
fit <- gls_estimate(m, B=.1)
se <- unname(fit["se"])
c <- unname(fit["halfwidth"]) / se
u <- .1 * abs(unname(fit["external_coefficient"])) / se
stopifnot(abs(pnorm(c-u)-pnorm(-c-u)-.95) < 1e-12)
limit <- gls_estimate(m, B=1e200)
trial <- gls_estimate(m, trial_only=TRUE)
stopifnot(isTRUE(all.equal(limit[c("estimate","halfwidth")],trial[c("estimate","halfwidth")], tolerance=1e-10)))
