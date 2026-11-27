library(hctBorrow)

near <- function(x, y, tol=1e-9)
    stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance=tol)))
fails <- function(x) stopifnot(inherits(try(force(x), silent=TRUE), "try-error"))

x <- c(-2, -1, 0, 1, 2, 3)
y <- c(1.1, 0.6, 2.1, 1.8, 3.4, 3.1)
pi <- c(.2, .3, .55, .7, .6, .8)
E <- external_regression(y, h=x, inclusion_prob=pi)
Z <- cbind(1, x)
w <- 1/pi
bread <- solve(crossprod(Z, w*Z))
slope <- drop(bread %*% crossprod(Z, w*y))
scores <- Z*(w*(y-drop(Z %*% slope)))
near(E$gamma, slope)
near(E$Vgamma, bread %*% crossprod(scores) %*% bread)
finite <- external_regression(y, h=x, inclusion_prob=pi, variance="finite_frame")
near(finite$Vgamma, bread %*% crossprod(sqrt(1-pi)*scores) %*% bread)

xt <- c(-2, .2, 1.1, 2, -.8, .5, 1.3, 2.1)
yt <- c(3, 1, 3.1, 4, 1.5, 2, 3.8, 5.5)
a <- rep(c(1, 0), each=4)
stack <- trial_moments(yt, a, xt, E)
internal <- trial_moments(yt, a, xt)
near(stack$Z[5], c(1, mean(xt)) %*% E$gamma)
near(stack$V[1:4, 1:4], internal$V)
unbiased <- trial_moments(yt, a, xt, E, arm_divisor="unbiased")
near(unbiased$V[1:4, 1:4], 4*internal$V/3)
C <- .01 * t(chol(internal$V))[, 1:2] %*% chol(E$Vgamma)
joint <- trial_moments(yt, a, xt, E, trial_cov=internal$V, cross_cov=C)
cross <- drop(C %*% c(1, mean(xt)))
d <- c(.5*E$gamma[2], 0, .5*E$gamma[2], 0)
near(joint$V[1:4, 5]-stack$V[1:4, 5], cross)
near(joint$V[5,5]-stack$V[5,5], 2*sum(d*cross))

# A generic, non-diagonal joint covariance has the same rank-one update.
w <- function(H, V, f) {
    s <- solve(V, H)
    drop(s %*% solve(crossprod(H, s), f))
}
for (mom in list(stack, joint)) {
    aa <- w(mom$H, mom$V, mom$f)
    full <- gls_fit(mom)
    free <- gls_fit(mom, method="trial")
    near(full$weights, aa)
    near(free$estimate, gls_fit(internal, method="trial")$estimate)
    fixed <- gls_fit(mom, method="fixed", B=.5)
    ab <- w(mom$H, mom$V+tcrossprod(.5*mom$b), mom$f)
    near(fixed$weights, ab)
    near(fixed$se^2, crossprod(ab, mom$V %*% ab))
    near(full$estimate-free$estimate, full$full_external_coefficient*full$D)
    iv <- fixed_interval(fixed, B=.7)
    shift <- .7 * abs(sum(ab*mom$b)) / fixed$se
    near(pnorm(iv["critical"]-shift)-pnorm(-iv["critical"]-shift), .95)
}

# Intercept-only example. All methods use the treated-minus-control direction.
H <- rbind(c(1,0), c(0,1), c(0,1))
V <- diag(c(.04, .04, .01))
f <- c(1,-1)
b <- c(0,0,1)
mom <- list(Z=c(7,5,6), H=H, V=V, f=f, b=b)
near(gls_fit(mom)$estimate, 1.2)
near(gls_fit(mom, method="trial")$estimate, 2)
near(gls_fit(mom, method="fixed", B=.5)$estimate, 2-.04/.30)
near(gls_fit(mom, method="clip_gap", B=.5)$estimate, 2-.8*.5)
near(gls_fit(mom, method="clip_gap", B=0)$estimate, 1.2)
near(gls_fit(mom, method="clip_gap", B=1)$estimate, 2)
near(gls_fit(mom, method="reml")$estimate, 2-.8*.05)
near(gls_fit(mom, method="threshold_reml")$estimate, 2-.8*.05)
near(gls_fit(mom, method="l1", cutoff=1.345)$estimate,
     2-.8*sqrt(.05)*1.345)
near(fixed_interval(gls_fit(mom, method="trial"), B=100)["critical"], qnorm(.975))
fails(fixed_interval(gls_fit(mom, method="reml")))

# Independent quadrature of the normal-Laplace marginal and endpoint rule.
tval <- gls_fit(mom)$T
dens <- function(c)
    integrate(function(u) dnorm(tval-u)*c*exp(-c*abs(u))/2,
              -Inf, Inf, rel.tol=1e-10)$value
rate <- optimize(dens, c(.05,1), maximum=TRUE, tol=1e-9)$maximum
near(gls_fit(mom, method="l1_eb")$retained, rate, 2e-6)
for (tval in c(-1e8, 1e8)) {
    mom$Z[3] <- 5+sqrt(.05)*tval
    near(tval*gls_fit(mom, method="l1_eb")$retained, 1, 1e-6)
}

# Invalid rank and source covariances fail explicitly. A singular external
# coordinate does not prevent fitting a nonsingular randomized comparison.
singular <- diag(c(.04, .04, 0))
near(gls_fit(c(7,5,6), H, singular, f, method="trial")$estimate, 2)
fails(gls_fit(c(7,5,6), H, singular, f))
fails(external_regression(y, cbind(x,x)))
fails(external_regression(y, x, c(0, pi[-1])))
fails(trial_moments(yt, a, xt, E, cross_cov=matrix(1e5, 4, 2)))
fails(gls_fit(mom$Z, H, V, f, b=H[,1], method="reml"))
near(gls_fit(mom$Z, H, V, f, b=H[,1], method="fixed", B=.5)$estimate,
     gls_fit(mom)$estimate, 1e-8)

# The trial rule excludes the external measurement at every precision.
for (v in c(1e-12, 1e-22)) {
    precise <- diag(c(1,1,v))
    z <- c(7,5,1e12)
    internal <- gls_fit(z, H, precise, f, method="trial")
    near(internal$estimate, 2)
    stopifnot(internal$weights[3] == 0)
    near(internal$se, sqrt(2))
    near(gls_fit(z, H, precise, f, method="reml")$estimate, 2, 1e-10)
    ordinary <- c(7, 5, 8)
    ext_fraction <- 1/(1+v+.5^2)
    near(gls_fit(ordinary, H, precise, f, method="fixed", B=.5)$estimate,
         2-3*ext_fraction)
    near(gls_fit(ordinary, H, precise, f, method="reml")$estimate, 2-1/3)
}

# An intercept fitted to constant external outcomes can have either exactly
# zero or roundoff-level sandwich variance. The randomized comparison is identical.
y <- c(2,4,3,6,4,8)
a <- c(0,0,0,1,1,1)
constant <- external_regression(rep(5,3))
included <- gls_fit(trial_moments(y,a,external=constant), method="trial")
omitted <- gls_fit(trial_moments(y,a), method="trial")
near(included$estimate, omitted$estimate)
near(included$se, omitted$se)
stopifnot(included$weights[3] == 0)

# More than 46,340 records per arm exceed a 32-bit integer squared.
n <- 50000L
for (divisor in c("empirical", "unbiased")) {
    large <- trial_moments(rep(c(-1,1), n), rep(c(0,1), each=n),
                           arm_divisor=divisor)
    near(diag(large$V), rep(1/(n - (divisor == "unbiased")), 2))
}

# A gap exactly parallel to the fitted mean has the same bias in every
# calibrated estimate. A large allowance still permits the usual mean.
same <- gls_fit(c(1,2,3), matrix(1,3,1), diag(3), 1, rep(1,3),
                method="fixed", B=1e12)
near(same$weights, rep(1/3,3))
near(same$external_coefficient, 1)

# A resolvable small departure can matter at a correspondingly large B.
b_near <- c(1,1,1+1e-11)
near_fit <- gls_fit(c(1,2,3), matrix(1,3,1), diag(3), 1, b_near,
                    method="fixed", B=1e11)
db <- b_near[3] - 1
res <- db*c(-1,-1,2)/3
oracle <- rep(1/3,3) - mean(b_near)*res/(1e-22 + sum(res^2))
near(near_fit$weights, oracle, 1e-12)
