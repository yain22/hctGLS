# Independent selected-source samples and full-covariance GLS.
# All paths are relative to this simulation script.

sample_source <- function(n, scenario, source, n_baseline=10L) {
  stopifnot(n_baseline %in% c(1L,10L))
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
    answer[[length(answer)+1L]] <- data.frame(X1=x[keep], Y=y0[keep], pi=prob[keep])
    remaining <- remaining - length(keep)
  }
  selected <- do.call(rbind, answer)
  if (n_baseline == 1L) {
    # Reproduce the separate one-covariate, 12-method archive.
    return(data.frame(X=selected$X1, X2=selected$X1^2, Y=selected$Y, pi=selected$pi))
  }
  # X2,...,X10 are independent of X1, the residual and both sampling designs.
  # Their distribution among selected participants is therefore still uniform.
  others <- matrix(runif(n * 9L, -1, 1), nrow=n,
                   dimnames=list(NULL, paste0('X', 2:10)))
  slopes <- rep(c(.20, -.20), length.out=9L)
  data.frame(X1=selected$X1, others, X1_sq=selected$X1^2,
             Y=selected$Y + drop(others %*% slopes), pi=selected$pi)
}

# The quadratic model adds one transformation of the first measured covariate.
study_basis <- function(data, degree=1L) {
  stopifnot(length(degree)==1L, degree %in% 1:2)
  terms <- if ('X1' %in% names(data)) {
    c(paste0('X',1:10), if (degree == 2L) 'X1_sq')
  } else c('X', if (degree == 2L) 'X2')
  stopifnot(all(terms %in% names(data)))
  terms
}

regression_summary <- local({
  # Parallel workers use sys.source(); interactive callers use source().
  # Read the package fit from this checkout so both use identical arithmetic.
  loaders <- which(vapply(seq_len(sys.nframe()), function(i) {
    fn <- sys.function(i)
    identical(fn, base::source) || identical(fn, base::sys.source)
  }, logical(1)))
  if (length(loaders)) {
    caller <- sys.frame(tail(loaders, 1L))
    path <- if (is.character(caller$ofile)) caller$ofile else caller$file
    if (isTRUE(caller$chdir)) path <- basename(path)
    rm(caller)
  } else path <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
  sys.source(file.path(dirname(path), "..", "..", "..", "R", "summaries.R"), envir=environment())
  function(external, degree, design) {
    h <- as.matrix(external[study_basis(external, degree)])
    fit <- external_regression(external$Y, h, if (design) external$pi)
    fit[c("gamma","Vgamma")]
  }
})

moment_stack <- function(trial, external, degree=1L, design=TRUE) {
  h <- as.matrix(trial[study_basis(trial, degree)])
  summary <- regression_summary(external, degree, design)
  moment_stack_from_summary(trial$Y, trial$A, h, summary$gamma, summary$Vgamma)
}

# When a column varies little around a large location, form differences to an
# observed reference first. Keep any part of the empirical mean lost on rounding.
sample_location <- function(x) {
  location <- colMeans(x)
  centred <- sweep(x, 2L, location)
  correction <- numeric(ncol(x))
  if (ncol(x)) {
    width <- apply(abs(centred), 2L, max)
    for (j in which(width > 0 & width < sqrt(.Machine$double.eps)*abs(location))) {
      origin <- x[1L,j]
      delta <- x[,j]-origin
      average <- mean(delta)
      centred[,j] <- delta-average
      correction[j] <- (origin-location[j])+average
    }
  }
  list(mean=location, centred=centred, correction=correction)
}

# The external study supplies its fitted intercept and slopes and their sampling
# covariance, in that order. Each column of h is the same baseline term, on the
# same scale and in the same order, as the corresponding external slope.
# The sources are independent. A matrix with zero columns gives an intercept-only fit.
moment_stack_from_summary <- function(Y, A, h, gamma, Vgamma) {
  h <- as.matrix(h)
  if (is.matrix(gamma) && any(dim(gamma) == 1L)) gamma <- drop(gamma)
  Vgamma <- as.matrix(Vgamma)
  p <- ncol(h)
  n <- nrow(h)
  stopifnot(is.numeric(h), all(is.finite(h)), is.numeric(Y), length(Y) == n,
            all(is.finite(Y)), length(A) == n, all(A %in% c(0, 1)),
            is.numeric(gamma), is.null(dim(gamma)), length(gamma) == p+1L, all(is.finite(gamma)),
            is.numeric(Vgamma), identical(dim(Vgamma), c(p+1L,p+1L)),
            all(is.finite(Vgamma)), isSymmetric(unname(Vgamma), tol=1e-8))
  # A release may be positional. Verify all available term labels before multiplying.
  basis <- colnames(h)
  if (!is.null(basis) && (anyNA(basis) || any(!nzchar(basis)) || anyDuplicated(basis)))
    stop("Trial basis names must be complete and distinct, or omitted.")
  expected <- if (!is.null(basis) || !p) c("(Intercept)", basis)
  for (labels in list(names(gamma), rownames(Vgamma), colnames(Vgamma))) {
    if (is.null(labels) || (!anyNA(labels) && all(labels == ""))) next
    if (tolower(labels[1L]) %in%
        c("", "1", "(intercept)", "intercept", "const", "constant", "alpha", "beta0"))
      labels[1L] <- "(Intercept)"
    if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels) ||
        labels[1L] != "(Intercept)" ||
        (!is.null(expected) && !identical(unname(labels), unname(expected))))
      stop("External coefficient and covariance labels must match the trial basis in order, with the intercept first.")
    expected <- unname(labels)
  }
  t <- A == 1L
  c <- !t
  nt <- sum(t); nc <- sum(c)
  stopifnot(nt > 0L, nc > 0L)
  cols <- seq_len(p)
  trial <- cbind(h,Y=Y)
  arm_t <- sample_location(trial[t,,drop=FALSE])
  arm_c <- sample_location(trial[c,,drop=FALSE])
  pooled <- sample_location(h)
  tr <- pooled$mean
  beta <- gamma[-1]
  ze <- c(1,tr)
  eta <- sum(ze*gamma)
  scale_eta <- sum(abs(ze*gamma))
  low <- c(arm_t$correction,arm_c$correction)
  intercept <- attr(gamma,"intercept_precision",exact=TRUE)
  if (!is.null(intercept) && !identical(unname(gamma[1L]),intercept$snapshot)) intercept <- NULL
  refined <- any(c(low,pooled$correction) != 0) || !is.null(intercept)
  if (refined || !is.finite(scale_eta) || (scale_eta > 0 && abs(eta) <= sqrt(.Machine$double.eps)*scale_eta)) {
    if (!requireNamespace("gmp", quietly=TRUE))
      stop("Install the R package gmp to evaluate this nearly cancelling prediction.")
    zq <- gmp::as.bigq(as.matrix(ze))+gmp::as.bigq(as.matrix(c(0,pooled$correction)))
    ge <- gmp::as.bigq(as.matrix(gamma))
    if (!is.null(intercept)) ge[1L] <- intercept$exact
    exact_eta <- gmp::crossprod(zq,ge)[1L]
    eta <- as.numeric(exact_eta)
  }
  ve <- drop(t(ze) %*% Vgamma %*% ze)
  magnitude <- sum(abs(ze) * drop(abs(Vgamma) %*% abs(ze)))
  if (refined || !is.finite(ve) || !is.finite(magnitude) ||
      (magnitude > 0 && abs(ve) <= sqrt(.Machine$double.eps)*magnitude)) {
    if (!requireNamespace("gmp", quietly=TRUE))
      stop("Install the R package gmp to evaluate this nearly cancelling covariance.")
    zq <- gmp::as.bigq(as.matrix(ze))+gmp::as.bigq(as.matrix(c(0,pooled$correction)))
    ve <- as.numeric(gmp::crossprod(zq, gmp::`%*%`(gmp::as.bigq(Vgamma), zq)))
  }
  if (!is.finite(ve) || ve < 0) stop("Invalid variance of the external prediction.")
  W <- c(arm_t$mean,arm_c$mean)
  Z <- c(W,eta)
  terms <- if (is.null(basis) && p) paste0("h",cols) else basis
  arm_labels <- c(terms,"Y")
  names(Z) <- make.unique(c(paste0("T.",arm_labels),paste0("C.",arm_labels),"external"))
  if (refined)
    attr(Z,"mean_precision") <- list(exact=c(gmp::as.bigq(W)+gmp::as.bigq(low),exact_eta),snapshot=as.numeric(Z))
  H <- matrix(0, 2*p+3, p+2)
  H[seq_len(p),seq_len(p)] <- diag(p)
  H[p+1,p+1] <- 1
  H[p+1+seq_len(p),seq_len(p)] <- diag(p)
  H[2*p+2,p+2] <- 1
  H[2*p+3,p+2] <- 1
  dimnames(H) <- list(names(Z),make.unique(c(terms,"mu1","mu0")))
  pt <- matrix(0,nt,2*p+3); pc <- matrix(0,nc,2*p+3)
  if (p) {
    centered_t <- arm_t$centred[,cols,drop=FALSE]
    centered_c <- arm_c$centred[,cols,drop=FALSE]
    pt[,seq_len(p)] <- centered_t
    pc[,p+1+seq_len(p)] <- centered_c
    pt[,2*p+3] <- (nt/n)*drop(centered_t %*% beta)
    pc[,2*p+3] <- (nc/n)*drop(centered_c %*% beta)
  }
  pt[,p+1] <- arm_t$centred[,p+1L]
  pc[,2*p+2] <- arm_c$centred[,p+1L]
  V <- crossprod(pt)/nt^2 + crossprod(pc)/nc^2
  V[2*p+3,2*p+3] <- V[2*p+3,2*p+3] + ve
  dimnames(V) <- list(names(Z),names(Z))
  last <- nrow(V)
  if (ve > 0 && ve <= sqrt(.Machine$double.eps)*V[last,last]) {
    # Preserve independent external noise before adding it to the trial contribution.
    if (!requireNamespace("gmp", quietly=TRUE))
      stop("Install the R package gmp to retain this small external variance.")
    rows <- seq_len(last-1L)
    d <- gmp::as.bigq(as.matrix(c((nt/n)*beta,0,(nc/n)*beta,0)))
    zq <- gmp::as.bigq(as.matrix(ze))+gmp::as.bigq(as.matrix(c(0,pooled$correction)))
    exact <- gmp::as.bigq(V)
    ad <- gmp::`%*%`(exact[rows,rows,drop=FALSE],d)
    exact[rows,last] <- exact[last,rows] <- ad
    exact[last,last] <- gmp::crossprod(d,ad)[1L] +
      gmp::crossprod(zq,gmp::`%*%`(gmp::as.bigq(Vgamma),zq))[1L]
    attr(V,"transport_precision") <- list(exact=exact,snapshot=as.numeric(V))
  }
  f <- c(rep(0,p),1,-1)
  b <- rep(0,length(Z))
  b[length(Z)] <- 1
  list(Z=Z,H=H,V=V,f=f,b=b,eta=eta,eta_variance=V[2*p+3,2*p+3],ve=ve)
}

gls_interval_halfwidth <- function(se, max_bias, alpha = .05) {
  stopifnot(length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1,
            length(se) == 1L, is.finite(se), se >= 0,
            length(max_bias) == 1L, is.finite(max_bias), max_bias >= 0)
  if (se == 0) return(max_bias)
  shift <- max_bias / se
  if (alpha > .9999 && shift < 40) {
    # Very small central probabilities need the inverse near zero.
    h <- (1 - alpha) / (2 * dnorm(shift))
    if ((1 + shift) * h < 1e-4)
      return(se * h * (1 + (1 - shift^2) * h^2 / 6))
  }
  upper <- qnorm(log(alpha) - log(2), lower.tail = FALSE, log.p = TRUE)
  if (max_bias == 0) return(se * upper)
  # Solve for the distance from the worst-case mean to the upper endpoint.
  # On this scale even a very large standardized bias has finite brackets.
  lower <- qnorm(alpha, lower.tail = FALSE)
  for (i in seq_len(55)) {
    mid <- (lower + upper) / 2
    short <- if (alpha > .9999)
      pnorm(mid) - pnorm(-mid - 2*shift) < 1 - alpha else
      pnorm(mid, lower.tail = FALSE) + pnorm(mid + 2*shift, lower.tail = FALSE) > alpha
    if (short) lower <- mid else upper <- mid
  }
  max_bias + se * upper
}

# Residualize the external-minus-control gap on the randomized baseline imbalance.
adjusted_control_gap <- function(moments) {
  p <- ncol(moments$H) - 2L
  d <- numeric(length(moments$Z))
  d[2L * p + 2:3] <- c(-1, 1)
  if (p > 0L) {
    J <- matrix(0, p, length(d))
    J[, seq_len(p)] <- diag(p)
    J[, p + 1L + seq_len(p)] <- -diag(p)
    d <- drop(d - d %*% moments$V %*% t(J) %*% solve(J %*% moments$V %*% t(J)) %*% J)
  }
  se <- sqrt(drop(d %*% moments$V %*% d))
  if (!is.finite(se) || se <= 0) stop("TAP requires a positive adjusted control gap standard error")
  c(z = sum(d * moments$Z) / se, se = se)
}

gls_estimate <- function(moments, B=0, trial_only=FALSE, alpha=.05) {
  stopifnot(length(B) == 1L, is.finite(B), B >= 0)
  Z <- moments$Z; H <- moments$H; V <- moments$V
  precise_z <- attr(Z,"mean_precision",exact=TRUE)
  if (!is.null(precise_z) && !identical(as.numeric(Z),precise_z$snapshot)) precise_z <- NULL
  if (trial_only) {
    rows <- seq_len(length(Z)-1L)
    Z <- Z[rows]; H <- H[rows,,drop=FALSE]; V <- V[rows,rows,drop=FALSE]
    if (!is.null(precise_z)) precise_z$exact <- precise_z$exact[rows]
  }
  # Rescaling the external row is algebraically neutral and avoids overflow in B^2.
  precise <- attr(V,"transport_precision",exact=TRUE)
  if (!is.null(precise) && !identical(as.numeric(V),precise$snapshot)) precise <- NULL
  use_exact <- !is.null(precise_z) || !is.null(precise)
  if (!use_exact) {
    scale <- rep(1, length(Z))
    if (!trial_only && B > 1) scale[length(Z)] <- 1/B
    design <- H*scale
    omega <- V*tcrossprod(scale)
    if (!trial_only) omega[nrow(V),ncol(V)] <- omega[nrow(V),ncol(V)] + (B*tail(scale,1L))^2
    wh <- solve(omega,design)
    a <- scale * drop(wh %*% solve(crossprod(design,wh),moments$f))
    estimate <- sum(a*Z)
    magnitude <- sum(abs(a*Z))
    if (!is.finite(magnitude) || (magnitude > 0 && abs(estimate) <= sqrt(.Machine$double.eps)*magnitude)) {
      # Adding a common location to both outcome means leaves the contrast
      # unchanged. Remove it before combining the estimated weights.
      location <- as.numeric(seq_len(ncol(H)) > ncol(H)-2L)
      active <- drop(H %*% location)
      if (sum(location*moments$f) == 0 && all(active %in% 0:1) && any(active == 1)) {
        shifted <- Z
        outcome <- which(active == 1)
        shifted[outcome] <- Z[outcome]-Z[outcome[1L]]
        estimate <- sum(a*shifted)
        magnitude <- sum(abs(a*shifted))
      }
      use_exact <- !is.finite(magnitude) ||
        (magnitude > 0 && abs(estimate) <= sqrt(.Machine$double.eps)*magnitude)
    }
    variance <- drop(t(a) %*% V %*% a)
  }
  if (use_exact) {
    if (!requireNamespace("gmp",quietly=TRUE))
      stop("Install the R package gmp for this nearly cancelling GLS contrast.")
    vq <- if (is.null(precise)) gmp::as.bigq(V) else precise$exact
    zq <- if (is.null(precise_z)) gmp::as.bigq(as.matrix(Z)) else gmp::as.bigq(as.matrix(precise_z$exact))
    omega <- vq
    last <- nrow(V)
    if (!trial_only) omega[last,last] <- omega[last,last] + gmp::as.bigq(B)^2
    hq <- gmp::as.bigq(H)
    wh <- gmp::solve.bigq(omega,hq)
    aq <- gmp::`%*%`(wh,gmp::solve.bigq(gmp::crossprod(hq,wh),gmp::as.bigq(as.matrix(moments$f))))
    a <- as.numeric(aq)
    estimate <- as.numeric(gmp::crossprod(aq,zq))
    variance <- as.numeric(gmp::crossprod(aq,gmp::`%*%`(vq,aq)))
  }
  a <- unname(a)
  stopifnot(max(abs(drop(crossprod(H,a))-moments$f)) < 1e-7)
  external_coefficient <- if (trial_only) 0 else tail(a,1)
  halfwidth <- gls_interval_halfwidth(sqrt(variance), B*abs(external_coefficient), alpha)
  c(estimate=estimate,se=sqrt(variance),halfwidth=halfwidth,
    external_coefficient=external_coefficient,retention=NA_real_,
    eta=moments$eta,eta_variance=moments$eta_variance)
}
