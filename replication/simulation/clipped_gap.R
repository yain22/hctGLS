# Intercept-only Gaussian experiment with a discrepancy clipped at B.
normal_mass <- function(c, v) pnorm(c-v) - pnorm(-c-v)
calibrate_clip <- function(bound, gap_se, compatible_se, r) {
  stopifnot(length(bound)==1L, length(gap_se)==1L, length(compatible_se)==1L,
            length(r)==1L, all(is.finite(c(bound,gap_se,compatible_se,r))),
            bound>=0, gap_se>0, compatible_se>0)
  if (bound==0 || r==0) {
    z <- qnorm(.975)
    return(data.frame(B=bound, grid_min_abs_gap=0, critical_low=z, critical_high=z,
                      width=2*compatible_se*z, width_ratio=1/sqrt(1+r^2),
                      coverage_zero=.95, coverage_bound=.95))
  }
  b <- bound/gap_se
  curvature <- dnorm(0)+2*dnorm(0)*dnorm(1)*(r^2+abs(r))
  integration_factor <- 2*b*curvature/12
  interpolation_factor <- 2*(r^2*dnorm(1)+abs(r)*dnorm(0)^2)/8
  spacing <- min(.0001, sqrt(1e-7/(integration_factor+interpolation_factor)))
  n <- ceiling(b/spacing)
  h <- b/n
  x <- (0:(2*n))*h
  grid <- function(c) {
    p <- normal_mass(c,r*x)
    y <- p*dnorm(x)
    half <- c(0,cumsum((head(y,-1)+tail(y,-1))*h/2)) + p*pnorm(-x)
    half[(n+1):1]+half[(n+1):(2*n+1)]
  }
  integration_error <- h^2*integration_factor
  interpolation_error <- h^2*interpolation_factor
  # Clipping the gap to the allowed range can only decrease its distance to
  # the true gap. The 99% trial-only half-width therefore brackets both roots.
  upper <- qnorm(.995)*sqrt(1+r^2)
  root <- function(level) uniroot(function(c) min(grid(c))-level,c(0,upper),tol=1e-13)$root
  lo <- root(.95-integration_error)
  trial_critical <- qnorm(.975)*sqrt(1+r^2)
  hi <- min(root(.95+integration_error+interpolation_error),trial_critical)
  # At an unresolved improvement, the trial-only width guarantees coverage.
  mid <- if (hi==trial_critical) hi else (lo+hi)/2
  t <- (which.min(grid(mid))-1)*h
  probability <- function(t) {
    tails <- pnorm(-b-t)*normal_mass(mid,r*(t+b)) + pnorm(t-b)*normal_mass(mid,r*(t-b))
    tails+integrate(function(u) normal_mass(mid,r*(t-u))*dnorm(u-t),-b,b,
                    abs.tol=1e-12,rel.tol=1e-12)$value
  }
  stopifnot(abs(probability(t)-min(grid(mid)))<integration_error+1e-9)
  data.frame(B=bound, grid_min_abs_gap=t*gap_se, critical_low=lo, critical_high=hi,
             width=2*compatible_se*mid,width_ratio=mid/(qnorm(.975)*sqrt(1+r^2)),
             coverage_zero=probability(0),coverage_bound=probability(b))
}
s <- sqrt(.25/25+.25/50)
sigma <- sqrt(.25/25+.25/75)
print(do.call(rbind,lapply(c(.1,.25,.5),calibrate_clip,gap_se=s,compatible_se=sigma,
                          r=-(2/3)*s/sigma)), row.names=FALSE, digits=9)
