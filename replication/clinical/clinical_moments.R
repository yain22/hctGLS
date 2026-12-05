# Reduced moment system for the complete-trial contrast and adjusted control gap.
# Inputs come from the RCT-only row of full_trial.R, before display rounding.
clinical_moments <- function(x) {
  stopifnot(nrow(x) == 1L)
  V <- matrix(c(x$sampling_se^2, x$covariance, x$covariance, x$gap_se^2), 2L)
  list(Z = c(x$estimate, x$gap), H = matrix(c(1, 0), 2L),
       V = V, f = 1, b = c(0, 1))
}
