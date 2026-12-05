# One external sample and the same randomized patients in all four settings.
strata_samples <- function(replicate) {
  set.seed(641830L + replicate)
  nt <- 200L
  nc <- 100L
  ne <- 1000L
  n <- nt + nc
  pr <- c(.25, .50, .25)
  x <- sample(-1:1, n, replace = TRUE, prob = pr)
  unif <- runif(n)
  z <- rnorm(n)
  arm <- sample(rep(c(1L, 0L), c(nt, nc)))
  xe <- sample(-1:1, ne, replace = TRUE, prob = pr)
  ue <- sample(c(-1, 1), ne, replace = TRUE)
  ze <- rnorm(ne)
  # X1 defines the three strata. The other nine baseline terms are continuous.
  extra_covariates <- function(size) {
    w <- matrix(runif(size * 9L, -1, 1), nrow = size)
    colnames(w) <- paste0('X', 2:10)
    w
  }
  w <- extra_covariates(n)
  we <- extra_covariates(ne)
  beta <- rep(c(.2, -.2), length.out = 9L)
  external <- data.frame(X1 = xe, we, X1_sq = xe^2, A = 0, pi = 1,
                         Y = 1 + 1.5*xe + drop(we %*% beta) + .8*ue + .6*ze)
  gaps <- list(agreement = 0*x, one_stratum = .4*(x == 1), cancellation = .4*x,
               beyond_allowance = .4*(x >= 0))
  trials <- lapply(gaps, function(gap) {
    # Conditional on trial entry and X1, P(U = 1) = (1 - gap/0.8)/2.
    u <- ifelse(unif < (1 - gap/.8)/2, 1, -1)
    data.frame(X1 = x, w, X1_sq = x^2, A = arm,
               Y = 1 + 1.5*x + drop(w %*% beta) + .8*u + .6*z + .25*arm)
  })
  list(trials = trials, external = external)
}
