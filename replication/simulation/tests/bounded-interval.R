# Check the fixed-bias interval and its limiting trial-only fit on synthetic data.
source("replication/simulation/R/gls_methods.R")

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

# At the largest representable significance level below one the central
# probability is far too small to recover by subtracting two rounded tails.
alpha <- 1 - .Machine$double.eps / 2
for (u in c(0, .5, 4, 8, 10, 20)) {
    h <- gls_interval_halfwidth(1, u, alpha)
    prob <- if (h < 1) h * integrate(function(t) dnorm(h*t-u), -1, 1)$value else
        pnorm(h-u) - pnorm(-h-u)
    stopifnot(h > 0, abs(prob / (1-alpha) - 1) < 1e-8)
}

# The first trial in S2 includes all ten covariates and the quadratic term.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(42000000L + 30000L + 1L)
tr <- sample_source(450L, "S2_projection", "trial")
tr$A <- sample(rep(0:1, c(150L, 300L)))
external <- sample_source(1000L, "S2_projection", "external")
m <- moment_stack(tr, external, degree=2L)
h <- as.matrix(tr[study_basis(tr, 2L)])
ext <- regression_summary(external, degree=2L, design=TRUE)
from_summary <- moment_stack_from_summary(tr$Y,tr$A,h,ext$gamma,ext$Vgamma)
stopifnot(isTRUE(all.equal(from_summary,m,tolerance=1e-14)))
stopifnot(!anyDuplicated(names(m$Z)),identical(names(m$Z),rownames(m$H)),
          identical(rownames(m$V),names(m$Z)),identical(colnames(m$V),names(m$Z)),
          identical(m$b,c(rep(0,nrow(m$H)-1L),1)))
if (requireNamespace("hctGLS",quietly=TRUE)) {
  direct <- hctGLS::gls_fit(m,method="fixed",B=.25)
  stand <- gls_estimate(m,B=.25)
  stopifnot(all.equal(unname(stand[c("estimate","se")]),c(direct$estimate,direct$se),tolerance=1e-10))
}
K <- 2^54
three <- list(Z=rep(K,3),H=rbind(c(1,0),c(0,1),c(0,1)),V=diag(c(.08,.08,.16)),f=c(1,-1))
for (B in c(0,.4,2)) {
  full <- gls_estimate(three,B=B)
  w <- .08/(.24+B^2)
  expected_se <- sqrt(.08+(1-w)^2*.08+w^2*.16)
  stopifnot(full["estimate"] == 0,abs(full["se"]-expected_se) < 1e-14)
}
release <- function(gamma,V,htrial=h) moment_stack_from_summary(tr$Y,tr$A,htrial,gamma,V)
basis_order <- seq_len(ncol(h))
basis_order[1:2] <- 2:1
swapped <- c(1L, 1L+basis_order)
is_error <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
stopifnot(is_error(release(ext$gamma[swapped],ext$Vgamma[swapped,swapped])),
          is_error(release(ext$gamma,ext$Vgamma[swapped,swapped])),
          is_error(release(ext$gamma,ext$Vgamma[swapped,swapped],unname(h))),
          is_error(release(setNames(ext$gamma,replace(names(ext$gamma),3L,"")),ext$Vgamma)),
          isTRUE(all.equal(release(unname(ext$gamma),unname(ext$Vgamma)),m)))
permuted <- release(ext$gamma[swapped],ext$Vgamma[swapped,swapped],h[,basis_order])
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
  xx <- c(0,0,4,4,0,4,4,4)
  base <- moment_stack_from_summary(y8,arm8,cbind(x=xx),c(0,1),diag(c(0,1)))
  shifted <- moment_stack_from_summary(y8,arm8,cbind(x=K+xx),c(-K,1),matrix(c(K^2,-K,-K,1),2))
  stopifnot(shifted$V[1,1]==1,abs(shifted$eta-mean(xx))<1e-14,
            max(abs(shifted$V-base$V))<1e-14)
  for (B in c(0,.3,2)) {
    ref <- gls_estimate(base,B=B)
    high <- gls_estimate(shifted,B=B)
    stopifnot(max(abs(ref[c("estimate","se")]-high[c("estimate","se")]))<1e-12)
  }
}
fit <- gls_estimate(m, B=.25)
se <- unname(fit["se"])
c <- unname(fit["halfwidth"]) / se
u <- .25 * abs(unname(fit["external_coefficient"])) / se
stopifnot(abs(pnorm(c-u)-pnorm(-c-u)-.95) < 1e-12)
limit <- gls_estimate(m, B=1e200)
trial <- gls_estimate(m, trial_only=TRUE)
stopifnot(isTRUE(all.equal(limit[c("estimate","halfwidth")],trial[c("estimate","halfwidth")], tolerance=1e-10)))
