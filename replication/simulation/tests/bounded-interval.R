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
release <- function(gamma,V,htrial=h) moment_stack_from_summary(tr$Y,tr$A,htrial,gamma,V)
swapped <- c(1L,3L,2L)
is_error <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
stopifnot(is_error(release(ext$gamma[swapped],ext$Vgamma[swapped,swapped])),
          is_error(release(ext$gamma,ext$Vgamma[swapped,swapped])),
          is_error(release(ext$gamma,ext$Vgamma[swapped,swapped],unname(h))),
          is_error(release(setNames(ext$gamma,c("1","X","")),ext$Vgamma)),
          isTRUE(all.equal(release(unname(ext$gamma),unname(ext$Vgamma)),m)))
permuted <- release(ext$gamma[swapped],ext$Vgamma[swapped,swapped],h[,2:1])
stopifnot(abs(permuted$eta-m$eta) < 1e-12,
          abs(gls_estimate(permuted)[1]-gls_estimate(m)[1]) < 1e-12)
if (requireNamespace("gmp",quietly=TRUE)) {
  large_cov <- 2^46 * matrix(c(9,-3,-3,1+2^-52),2)
  small_variance <- moment_stack_from_summary(c(0,1,1,-1), c(1,1,0,0),
                                              cbind(x=c(2,4,2,4)),c(0,0),large_cov)
  stopifnot(small_variance$ve == 9/64)
  K <- 2^54
  shifted <- moment_stack_from_summary(c(0,1,1,-1), c(1,1,0,0), cbind(x=rep(K+4,4)),
                                       c(-(.75*K+4),.75),diag(2))
  stopifnot(shifted$eta == -1)
  arm8 <- rep(c(1,0),each=4)
  h8 <- cbind(x=rep(c(-2,-2,2,2),2))
  y8 <- rep(c(-2,2,-2,2),2)+1+2*arm8
  summary8 <- moment_stack_from_summary(y8,arm8,h8,c(0,2),diag(c(2^-55,1)))
  recovered <- gls_estimate(summary8)
  stopifnot(summary8$V[5,5] == 2, abs(recovered["estimate"]-7/3)<1e-12,
            abs(recovered["se"]-sqrt(5/3))<1e-12)
}
fit <- gls_estimate(m, B=.1)
se <- unname(fit["se"])
c <- unname(fit["halfwidth"]) / se
u <- .1 * abs(unname(fit["external_coefficient"])) / se
stopifnot(abs(pnorm(c-u)-pnorm(-c-u)-.95) < 1e-12)
limit <- gls_estimate(m, B=1e200)
trial <- gls_estimate(m, trial_only=TRUE)
stopifnot(isTRUE(all.equal(limit[c("estimate","halfwidth")],trial[c("estimate","halfwidth")], tolerance=1e-10)))
