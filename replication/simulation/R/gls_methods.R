# Independent selected-source samples and full-covariance GLS.
# All paths are relative to this simulation script.

sample_source <- function(n, scenario, source) {
  answer <- vector('list', 0L)
  remaining <- n
  while (remaining > 0L) {
    size <- max(100L, ceiling(3.5 * remaining))
    x <- runif(size, -1, 1)
    eps <- rnorm(size)
    curvature <- if (scenario == 'S2_projection') 2 else 0
    y0 <- 1 + 1.5 * x + curvature * (x^2 - 1/3) + eps
    prob <- if (source == 'trial') .4 + .2*x else .4 - .2*x
    if (source == 'external' && scenario == 'S1_external_selection')
      prob <- plogis(-.3 - .8*x + eps)
    if (source == 'trial' && scenario == 'S2_projection')
      prob <- .1 + .8*x^2
    if (source == 'trial' && scenario == 'S3_trial_selection')
      prob <- plogis(-.3 + .4*x + .8*eps)
    if (scenario == 'S4_shared_selection')
      prob <- prob * plogis(eps)
    keep <- which(runif(size) < prob)
    keep <- head(keep, remaining)
    answer[[length(answer)+1L]] <- data.frame(X=x[keep], Y=y0[keep], pi=prob[keep])
    remaining <- remaining - length(keep)
  }
  do.call(rbind, answer)
}

regression_summary <- function(external, degree, design) {
  h <- as.matrix(external['X'])
  if (degree == 2L) h <- cbind(h, X2=external$X^2)
  z <- cbind(1, h)
  d <- if (design) 1/external$pi else rep(1, nrow(z))
  bread <- crossprod(z, d*z)
  bread_inv <- solve(bread)
  gamma <- drop(bread_inv %*% crossprod(z, d*external$Y))
  residual <- external$Y - drop(z %*% gamma)
  influence <- z * (d*residual)
  # Independent draws from the selected external law: sandwich about gamma_U
  # after inverse-probability weighting; the normalizing weight cancels.
  Vgamma <- bread_inv %*% crossprod(influence) %*% bread_inv
  list(gamma=gamma, Vgamma=Vgamma)
}

moment_stack <- function(trial, external, degree=1L, design=TRUE) {
  h <- as.matrix(trial['X'])
  if (degree == 2L) h <- cbind(h, X2=trial$X^2)
  p <- ncol(h)
  n <- nrow(h)
  t <- trial$A == 1L
  c <- !t
  nt <- sum(t); nc <- sum(c)
  ht <- colMeans(h[t,,drop=FALSE]); hc <- colMeans(h[c,,drop=FALSE])
  tr <- colMeans(h)
  summary <- regression_summary(external, degree, design)
  beta <- summary$gamma[-1]
  ze <- c(1,tr)
  eta <- sum(ze*summary$gamma)
  ve <- drop(t(ze) %*% summary$Vgamma %*% ze)
  Z <- c(ht, mean(trial$Y[t]), hc, mean(trial$Y[c]), eta)
  H <- matrix(0, 2*p+3, p+2)
  H[seq_len(p),seq_len(p)] <- diag(p)
  H[p+1,p+1] <- 1
  H[p+1+seq_len(p),seq_len(p)] <- diag(p)
  H[2*p+2,p+2] <- 1
  H[2*p+3,p+2] <- 1
  pt <- matrix(0,nt,2*p+3); pc <- matrix(0,nc,2*p+3)
  pt[,seq_len(p)] <- sweep(h[t,,drop=FALSE],2,ht)
  pt[,p+1] <- trial$Y[t]-mean(trial$Y[t])
  pc[,p+1+seq_len(p)] <- sweep(h[c,,drop=FALSE],2,hc)
  pc[,2*p+2] <- trial$Y[c]-mean(trial$Y[c])
  pt[,2*p+3] <- (nt/n)*drop(sweep(h[t,,drop=FALSE],2,ht) %*% beta)
  pc[,2*p+3] <- (nc/n)*drop(sweep(h[c,,drop=FALSE],2,hc) %*% beta)
  V <- crossprod(pt)/nt^2 + crossprod(pc)/nc^2
  V[2*p+3,2*p+3] <- V[2*p+3,2*p+3] + ve
  f <- c(rep(0,p),1,-1)
  list(Z=Z,H=H,V=V,f=f,eta=eta,eta_variance=V[2*p+3,2*p+3],ve=ve)
}

gls_estimate <- function(moments, B=0, trial_only=FALSE) {
  Z <- moments$Z; H <- moments$H; V <- moments$V
  if (trial_only) {
    rows <- seq_len(length(Z)-1L)
    Z <- Z[rows]; H <- H[rows,,drop=FALSE]; V <- V[rows,rows,drop=FALSE]
  }
  omega <- V
  if (!trial_only) omega[nrow(V),ncol(V)] <- omega[nrow(V),ncol(V)] + B^2
  wh <- solve(omega,H)
  a <- drop(wh %*% solve(crossprod(H,wh),moments$f))
  stopifnot(max(abs(drop(crossprod(H,a))-moments$f)) < 1e-7)
  estimate <- sum(a*Z)
  variance <- drop(t(a) %*% V %*% a)
  external_coefficient <- if (trial_only) 0 else tail(a,1)
  se <- sqrt(variance)
  bias_ratio <- B * abs(external_coefficient) / se
  critical <- if (bias_ratio == 0) qnorm(.975) else
    uniroot(function(c) pnorm(c - bias_ratio) - pnorm(-c - bias_ratio) - .95,
            c(0, bias_ratio + 9), tol = 1e-12)$root
  halfwidth <- critical * se
  c(estimate=estimate,se=sqrt(variance),halfwidth=halfwidth,
    external_coefficient=external_coefficient,retention=NA_real_,
    eta=moments$eta,eta_variance=moments$eta_variance)
}
