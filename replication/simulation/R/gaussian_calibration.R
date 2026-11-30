# Gaussian calibration conditional on a known joint covariance.
normal_mass <- function(c, shift) pnorm(c - shift) - pnorm(-c - shift)

gauss_rule <- function(n, weight = "legendre") {
  j <- seq_len(n - 1)
  off <- if (weight == "legendre") j / sqrt(4 * j^2 - 1) else sqrt(j)
  A <- matrix(0, n, n)
  A[cbind(j, j + 1)] <- off
  A <- A + t(A)
  e <- eigen(A, symmetric = TRUE)
  i <- order(e$values)
  list(x = e$values[i], w = e$vectors[1, i]^2 * if (weight == "legendre") 2 else 1)
}

eb_rate <- function(t) {
  if (t <= 1) return(Inf)
  log_density <- function(log_rate) {
    c <- exp(log_rate)
    a <- -c * t + pnorm(t - c, log.p = TRUE)
    b <- c * t + pnorm(-t - c, log.p = TRUE)
    m <- max(a, b)
    log_rate - log(2) + c^2 / 2 + m + log(exp(a - m) + exp(b - m))
  }
  fit <- optimize(log_density, c(-14, log(max(5, 2*t))), maximum = TRUE, tol = 1e-12)
  if (fit$objective > dnorm(t, log = TRUE)) exp(fit$maximum) else Inf
}

eb_curve <- function(maximum) {
  kink <- uniroot(function(t) eb_rate(t) - t, c(1.4, 1.5), tol = 1e-12)$root
  x <- seq(kink, maximum, length.out = ceiling((maximum - kink)/.002) + 1)
  y <- c(kink, pmin(x[-1], vapply(x[-1], eb_rate, numeric(1))))
  curve <- splinefun(x, y, method = "hyman")
  check <- c(seq(kink, maximum, length.out = 401), kink + c(1e-6, 1e-5, 1e-4, .001))
  error <- max(abs(curve(check) - pmin(check, vapply(check, eb_rate, numeric(1)))))
  stopifnot(error < 2e-6)
  list(kink = kink, curve = curve, error = error)
}

rule_cutoff <- function(method, eb = NULL) {
  switch(method, design_REML = 1, design_REML_95 = qnorm(.975),
         design_L1_1345 = 1.345, design_L1_196 = 1.96,
         design_L1_EB = eb$kink, stop("Unknown adaptive rule"))
}

gaussian_coverage <- function(method, ratio, bound, t, order = 16, eb = NULL) {
  cutoff <- rule_cutoff(method, eb)
  limit <- bound + 10
  breaks <- seq(cutoff, limit, length.out = ceiling((limit - cutoff)/2) + 1)
  left <- c(-rev(breaks[-1]), head(breaks, -1))
  right <- c(-rev(head(breaks, -1)), breaks[-1])
  g <- gauss_rule(order)
  half <- (right - left)/2
  u <- as.vector((right + left)/2 + outer(half, g$x))
  w <- as.vector(outer(half, g$w))
  psi <- if (method %in% c("design_REML", "design_REML_95")) {
    1/u
  } else if (method == "design_L1_EB") {
    sign(u) * eb$curve(abs(u))
  } else {
    sign(u) * cutoff
  }
  central <- pnorm(cutoff - t) - pnorm(-cutoff - t)
  masses <- sweep(dnorm(outer(t, u, "-")), 2, w, "*")
  shift <- ratio * outer(t, u - psi, "-")
  function(c) central * normal_mass(c, ratio*t) + rowSums(masses * normal_mass(c, shift))
}

calibrate_rule <- function(method, ratio, bounds, eb = NULL) {
  bounds <- sort(unique(bounds))
  maximum <- max(bounds)
  dt <- .01
  stopifnot(all(abs(bounds / dt - round(bounds / dt)) < 1e-7))
  t <- (0:round(maximum/dt))*dt
  tv <- 2*pnorm(dt/4) - 1
  target <- .95 + tv + 2e-6
  for (order in c(16, 32, 64, 128)) {
    prob <- gaussian_coverage(method, ratio, maximum, t, order, eb)
    lo <- rep(0, length(t))
    hi <- rep(3 + ratio*(maximum + 5), length(t))
    stopifnot(all(prob(hi) > target))
    for (i in seq_len(30)) {
      mid <- (lo + hi)/2
      enough <- prob(mid) >= target
      hi[enough] <- mid[enough]
      lo[!enough] <- mid[!enough]
    }
    out <- do.call(rbind, lapply(bounds, function(b) {
      j <- which.max(hi[seq_len(round(b/dt) + 1)])
      value <- hi[j] + ratio*dt/2 + 2e-5 + 2e-6*ratio
      refined <- gaussian_coverage(method, ratio, maximum, t[j], 2*order, eb)(hi[j])
      data.frame(method = method, critical_r_upper = ratio, critical_b_upper = b,
                 critical_value = value, grid_critical = hi[j], worst_grid_t = t[j],
                 coverage_target = target, refined_coverage_at_grid_critical = refined,
                 t_grid_step = dt, t_grid_tv_guard = tv, deterministic_critical_guard = ratio*dt/2,
                 quadrature_order = order)
    }))
    if (all(out$refined_coverage_at_grid_critical >= target - 1e-6)) return(out)
  }
  stop("Failed doubled-order coverage check for ", method, " at ratio ", ratio)
}

calibration_key <- function(x) {
  paste(x$method, round(x$critical_r_upper, 10), round(x$critical_b_upper, 10))
}

folded_critical <- function(bias) {
  lo <- 0*bias
  hi <- abs(bias) + 9
  for (i in seq_len(55)) {
    mid <- (lo + hi)/2
    enough <- normal_mass(mid, bias) >= .95
    hi[enough] <- mid[enough]
    lo[!enough] <- mid[!enough]
  }
  hi
}
