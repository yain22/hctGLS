# Full-stack L1/L2 rules from the supplied summary-design note, Sections 7-8.
# Inference is added separately through the Proposition 5 calibration.

normal_laplace_logdensity <- function(c, t) {
  first <- -c*t + pnorm(t-c, log.p=TRUE)
  second <- c*t + pnorm(-t-c, log.p=TRUE)
  maximum <- pmax(first,second)
  log(c/2) + c^2/2 + maximum + log(exp(first-maximum)+exp(second-maximum))
}

eb_cutoff <- function(t) {
  t <- abs(t)
  if (t <= 1) return(Inf)
  # Only min(t,c_hat) enters the point rule. Arbitrarily near t=1 the
  # exact finite maximizer can exceed this upper limit; all such c>t give
  # the same full-borrowing contribution. Report only the effective cutoff.
  upper <- max(50,2*t)
  grid <- seq(log(1e-6),log(upper),length.out=61)
  values <- normal_laplace_logdensity(exp(grid),t)
  peak <- which.max(values)
  interval <- grid[c(max(1L,peak-1L),min(length(grid),peak+1L))]
  fitted <- optimize(function(logc) -normal_laplace_logdensity(exp(logc),t),
                     interval=interval,tol=1e-10)
  finite <- exp(fitted$minimum)
  if (-fitted$objective < dnorm(t,log=TRUE)) return(Inf)
  finite
}

penalty_reduction <- function(moments) {
  Z <- moments$Z;H <- moments$H;V <- moments$V;f <- moments$f
  vi <- solve(V)
  G <- solve(crossprod(H,vi %*% H), t(H) %*% vi)
  M <- vi - vi %*% H %*% G
  M <- (M+t(M))/2
  b <- c(rep(0,length(Z)-1L),1)
  s2 <- 1/drop(crossprod(b,M %*% b))
  stopifnot(is.finite(s2),s2>0)
  s <- sqrt(s2)
  D <- s2*drop(crossprod(b,M %*% Z))
  a0 <- drop(t(G) %*% f)
  tau0 <- sum(a0*Z)
  a0b <- sum(a0*b)
  sigma0 <- sqrt(drop(crossprod(a0,V %*% a0)))
  trial <- tau0-a0b*D
  list(s=s,D=D,T=D/s,a0b=a0b,tau0=tau0,trial=trial,
       sigma0=sigma0,r_abs=abs(a0b*s/sigma0),G=G,M=M,a0=a0)
}

penalty_point_estimates <- function(moments,B=.5,dr=.025,db=.25) {
  q <- penalty_reduction(moments)
  t <- q$T
  cutoff <- eb_cutoff(t)
  psi_reml <- if(abs(t)<=1) t else 1/t
  threshold <- qnorm(.975)
  psi_threshold <- if(abs(t)<=threshold) t else 1/t
  clip <- function(t,c) max(-c,min(c,t))
  psi <- c(design_REML=psi_reml,design_REML_95=psi_threshold,
           design_L1_1345=clip(t,1.345),design_L1_196=clip(t,1.96),
           design_L1_EB=clip(t,cutoff))
  eta <- t-psi
  effective_cutoff <- c(NA_real_,NA_real_,1.345,1.96,min(abs(t),cutoff))
  # At T=0 every listed rule gives full borrowing.
  shrinkage <- if(t==0) rep(1,length(psi)) else psi/t
  equivalent <- q$s^2*(1/shrinkage-1)
  out <- data.frame(method=names(psi),estimate=q$tau0-q$a0b*q$s*eta,
                    sigma0=q$sigma0,r_abs=q$r_abs,b_bound=B/q$s,
                    s_star=q$s,D_star=q$D,T=t,full_estimate=q$tau0,
                    trial_estimate=q$trial,a0b=q$a0b,eta_rule=unname(eta),
                    psi_rule=unname(psi),kappa2_equivalent=unname(equivalent),
                    cutoff_effective=effective_cutoff,
                    critical_r_upper=ceiling(q$r_abs/dr)*dr,
                    critical_b_upper=ceiling((B/q$s)/db)*db,
                    B=B,r_grid_step=dr,b_grid_step=db,error='ok',row.names=NULL)
  out
}
