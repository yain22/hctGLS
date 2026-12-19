retained_arm_fit <- function(trial, x, gamma, included, condition_on_eligible = FALSE) {
  beta <- gamma[-1L]
  # Trial-arm sample sizes are fixed. For the complete-record analysis the
  # below-cutoff counts are random within arm. For a restricted analysis
  # condition directly on the two below-cutoff counts.
  rows <- lapply(c(1L, 0L), function(a) which(included & trial$A == a))
  n <- lengths(rows)
  hx <- lapply(rows, function(i) colMeans(x[i, , drop = FALSE]))
  my <- vapply(rows, function(i) mean(trial$Y[i]), numeric(1))
  xc <- Map(function(i, m) sweep(x[i, , drop = FALSE], 2, m), rows, hx)
  yc <- Map(function(i, m) trial$Y[i] - m, rows, my)
  xx <- Map(function(m, k) crossprod(m) / k^2, xc, n)
  xy <- Map(function(m, v, k) drop(crossprod(m, v)) / k^2, xc, yc, n)
  A <- xx[[1L]] + xx[[2L]]
  imbalance <- hx[[1L]] - hx[[2L]]
  direction <- drop(solve(A, imbalance))
  slope <- drop(solve(A, xy[[1L]] + xy[[2L]]))
  # Subtracting the treated share times beta from the gap-adjustment slope
  # cancels the treated share in the pooled prediction, including its derivative.
  gap_slope <- drop(solve(A, xy[[2L]] - xx[[2L]] %*% beta))
  estimate <- my[1L] - my[2L] - sum(imbalance * slope)
  gap <- sum(c(1, hx[[2L]]) * gamma) - my[2L] - sum(imbalance * gap_slope)
  gamma_gradient <- c(1, hx[[2L]] + drop(xx[[2L]] %*% direction))

  contributions <- matrix(0, nrow(trial), 2L)
  for (j in seq_along(rows)) {
    i <- rows[[j]]
    k <- n[j]
    sign <- c(1, -1)[j]
    change <- yc[[j]]
    profile <- xc[[j]]
    comparison_residual <- change - drop(profile %*% slope)
    registry_residual <- change - drop(profile %*% beta)
    gap_adjustment <- drop(profile %*% gap_slope)
    direct <- cbind(sign * comparison_residual,
                    -(j == 2L) * registry_residual - sign * gap_adjustment)
    # Differentiate each fitted slope via d(A^-1 b) = A^-1(db - dA slope).
    slope_terms <- drop(profile %*% direction) *
      cbind(comparison_residual, (j == 2L) * registry_residual - gap_adjustment)
    average <- colMeans(slope_terms)
    contributions[i, ] <- direct / k - sweep(slope_terms, 2, average) / k^2
    if (!condition_on_eligible) {
      # Covariance of a sampled arm mean also depends on its eligible count.
      arm <- which(trial$A == c(1L, 0L)[j])
      count_if <- as.numeric(included[arm]) - k / length(arm)
      contributions[arm, ] <- contributions[arm, ] + outer(count_if, average) / k^2
    }
  }
  list(estimate = estimate, effect_if = contributions[, 1L], gap = gap,
       gap_if = contributions[, 2L], gamma_gradient = gamma_gradient)
}
