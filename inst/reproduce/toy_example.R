library(hctBorrow)

# Four external controls with known sampling probabilities.
external <- external_regression(
    y = c(1, 2, 3, 5),
    inclusion_prob = c(0.25, 0.25, 0.50, 0.50)
)

# Six randomized trial participants. A = 1 denotes treatment.
stack <- trial_moments(
    y = c(2, 4, 3, 6, 4, 8),
    a = c(0, 0, 0, 1, 1, 1),
    external = external,
    arm_divisor = "unbiased"
)
trial <- gls_fit(stack, method = "trial")
full <- gls_fit(stack, method = "full")
fixed <- gls_fit(stack, method = "fixed", B = 0.5)
print(c(trial = trial$estimate, full = full$estimate, fixed = fixed$estimate))
print(fixed_interval(fixed, B = 0.5))
