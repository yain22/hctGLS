script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
kernel <- file.path(here, "../simulation/R/gaussian_calibration.R")
source(kernel)

# Independent retained-rate score, quadrature grid and adaptive integration.
folder <- file.path(here, "results")
mills <- function(x) {
  out <- exp(pnorm(-x, log.p = TRUE) - dnorm(x, log = TRUE))
  large <- x > 35
  z <- 1/x[large]
  out[large] <- z * (1 - z^2 + 3*z^4 - 15*z^6 + 105*z^8 - 945*z^10)
  out
}
eb_score <- function(c, u) {
  a <- mills(c-u)
  b <- mills(c+u)
  1/c + ((c-u)*a + (c+u)*b - 2)/(a+b)
}
kink <- uniroot(function(u) eb_score(u,u), c(1.2, 1.7), tol = 1e-14)$root
retained <- function(u, method) {
  cutoff <- rule_cutoff(method, list(kink = kink))
  outside <- abs(u) > cutoff
  v <- abs(u[outside])
  rate <- if (method == "design_L1_EB") {
    vapply(v, function(x) uniroot(function(rate) eb_score(rate, x), c(1e-6, x), tol = 2e-14)$root, numeric(1))
  } else if (method %in% c("design_REML", "design_REML_95")) {
    1/v
  } else cutoff
  u[outside] <- sign(u[outside])*rate
  u
}
points <- read.csv(file.path(folder, "adaptive_points.csv"))
intervals <- read.csv(file.path(folder, "adaptive_intervals.csv"))
limit <- ceiling(max(points$B/points$s_star)) + 13
locations <- unique(c(seq(0,limit,length.out=221), .99,1,1.001,1.1,1.2,1.3,1.4,1.42,
                      kink,kink+1e-5, abs(points$T),18.75,20:22))
rates <- unique(c(exp(seq(log(.001),log(100),length.out=800)), exp(seq(log(100),log(1e4),length.out=60))))
err <- vapply(locations,function(u) {
  log_ratio <- function(c) log(c/2) + log(mills(c-u)+mills(c+u))
  logp <- log_ratio(rates)
  n <- length(logp)
  peaks <- which(logp[2:(n-1)] > logp[3:n] & logp[2:(n-1)] >= logp[1:(n-2)]) + 1
  best <- 0
  rate <- Inf
  for (j in peaks) {
    fit <- optimize(function(x) log_ratio(exp(x)), log(rates[c(j-1,j+1)]), maximum=TRUE, tol=1e-13)
    if (fit$objective > best + 1e-10) {
      best <- fit$objective
      rate <- exp(fit$maximum)
    }
  }
  abs(min(u,rate) - retained(u, "design_L1_EB"))
},numeric(1))
stopifnot(max(err) < 2e-6)
make_nodes <- function(method) {
  cut <- rule_cutoff(method,list(kink=kink))
  grid <- sort(unique(c(seq(-limit,limit),-cut,cut)))
  half <- diff(grid)/2
  g <- gauss_rule(28)
  u <- as.vector(head(grid,-1) + half + outer(half,g$x))
  list(u=u, w=as.vector(outer(half,g$w)), residual=retained(u,method)-u)
}
methods <- unique(intervals$method)
nodes <- setNames(lapply(methods, make_nodes), methods)
evaluate <- function(j) {
  row <- intervals[j,]
  point <- points[points$method == row$method & points$B == row$B,]
  stopifnot(nrow(point)==1, abs((row$upper-row$lower)/2 - row$critical_value*point$sigma0)<1e-12)
  r <- abs(point$a0b)*point$s_star/point$sigma0
  bound <- row$B/point$s_star
  g <- nodes[[row$method]]
  coverage <- function(t) {
    shift <- r*outer(t,g$residual,"+")
    c <- normal_mass(row$critical_value,shift)*dnorm(outer(t,g$u,"-"))
    rowSums(sweep(c,2,g$w,"*"))
  }
  t <- seq(0,bound,length.out=ceiling(bound/.001)+1)
  p <- unlist(lapply(split(t, ceiling(seq_along(t)/150)), coverage),use.names=FALSE)
  n <- length(p)
  worst <- if (p[1]<p[n]) 1 else n
  x <- t[worst]
  minimum <- p[worst]
  if (!(row$method %in% c("design_L1_1345","design_L1_196"))) {
    valleys <- which(p[2:(n-1)] < p[1:(n-2)] & p[2:(n-1)] <= p[3:n])+1
    for (i in valleys) {
      fit <- optimize(coverage, t[c(i-1,i+1)],tol=1e-12)
      if (fit$objective < minimum) {
        x <- fit$minimum
        minimum <- fit$objective
      }
    }
  }
  cut <- rule_cutoff(row$method,list(kink=kink))
  breaks <- sort(unique(pmax(-12,pmin(12,c(-12,12,-cut-x,cut-x)))))
  integrand <- function(z) dnorm(z)*normal_mass(row$critical_value,r*(retained(x+z,row$method)-z))
  second <- sum(vapply(seq_len(length(breaks)-1), function(i)
    integrate(integrand, breaks[i], breaks[i+1], rel.tol=1e-12, abs.tol=1e-12)$value,numeric(1)))
  guard <- (1+r)*dnorm(0)*diff(t[1:2])/2
  data.frame(method=row$method, B=row$B, r_abs=r, standardized_gap_bound=bound, worst_abs_t=x,
             minimum_coverage=minimum, grid_lower_coverage=min(p)-guard, quadrature_difference=abs(second-minimum))
}
out <- do.call(rbind, lapply(seq_len(nrow(intervals)),evaluate))
stopifnot(all(out$quadrature_difference < 2e-8), all(out$grid_lower_coverage >= .95))
write.csv(out,file.path(folder,"calibration_check.csv"),row.names=FALSE)
