# Draw the shared external sample and randomized trial patients for one paired replicate.
strata_samples <- function(replicate) {
  set.seed(641830L + replicate)
  nt <- 200L
  nc <- 100L
  ne <- 1000L
  n <- nt + nc
  pr <- c(.25, .50, .25)
  X <- sample(-1:1, n, replace = TRUE, prob = pr)
  unif <- runif(n)
  Z <- rnorm(n)
  A <- sample(rep(c(1L, 0L), c(nt, nc)))
  Xe <- sample(-1:1, ne, replace = TRUE, prob = pr)
  Ue <- sample(c(-1, 1), ne, replace = TRUE)
  external <- data.frame(X = Xe, X2 = Xe^2, A = 0, pi = 1,
                         Y = 1 + 1.5*Xe + .8*Ue + .6*rnorm(ne))
  gaps <- list(agreement = 0*X, one_stratum = .4*(X == 1), cancellation = .4*X,
               beyond_allowance = .4*(X >= 0))
  trials <- lapply(gaps, function(gap) {
    # Conditional on entry and X, P(U = 1) = (1 - gap/0.8)/2.
    U <- ifelse(unif < (1 - gap/.8)/2, 1, -1)
    data.frame(X = X, X2 = X^2, A = A, Y = 1 + 1.5*X + .8*U + .6*Z + .25*A)
  })
  list(trials = trials, external = external)
}
