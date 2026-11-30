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

gls_interval_halfwidth <- function(se, max_bias, alpha = .05) {
  stopifnot(length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1,
            length(se) == 1L, is.finite(se), se >= 0,
            length(max_bias) == 1L, is.finite(max_bias), max_bias >= 0)
  if (se == 0) return(max_bias)
  upper <- qnorm(log(alpha) - log(2), lower.tail = FALSE, log.p = TRUE)
  if (max_bias == 0) return(se * upper)
  # Solve for the distance from the worst-case mean to the upper endpoint.
  # On this scale even a very large standardized bias has finite brackets.
  shift <- max_bias / se
  lower <- qnorm(alpha, lower.tail = FALSE)
  for (i in seq_len(55)) {
    mid <- (lower + upper) / 2
    misses <- pnorm(mid, lower.tail = FALSE) + pnorm(mid + 2*shift, lower.tail = FALSE)
    if (misses > alpha) lower <- mid else upper <- mid
  }
  max_bias + se * upper
}

gls_estimate <- function(moments, B=0, trial_only=FALSE, alpha=.05) {
  stopifnot(length(B) == 1L, is.finite(B), B >= 0)
  Z <- moments$Z; H <- moments$H; V <- moments$V
  if (trial_only) {
    rows <- seq_len(length(Z)-1L)
    Z <- Z[rows]; H <- H[rows,,drop=FALSE]; V <- V[rows,rows,drop=FALSE]
  }
  # Rescaling the external row is algebraically neutral and avoids overflow in B^2.
  scale <- rep(1, length(Z))
  if (!trial_only && B > 1) scale[length(Z)] <- 1/B
  design <- H*scale
  omega <- V*tcrossprod(scale)
  if (!trial_only) omega[nrow(V),ncol(V)] <- omega[nrow(V),ncol(V)] + (B*tail(scale,1L))^2
  wh <- solve(omega,design)
  a <- scale * drop(wh %*% solve(crossprod(design,wh),moments$f))
  stopifnot(max(abs(drop(crossprod(H,a))-moments$f)) < 1e-7)
  estimate <- sum(a*Z)
  variance <- drop(t(a) %*% V %*% a)
  external_coefficient <- if (trial_only) 0 else tail(a,1)
  halfwidth <- gls_interval_halfwidth(sqrt(variance), B*abs(external_coefficient), alpha)
  c(estimate=estimate,se=sqrt(variance),halfwidth=halfwidth,
    external_coefficient=external_coefficient,retention=NA_real_,
    eta=moments$eta,eta_variance=moments$eta_variance)
}
