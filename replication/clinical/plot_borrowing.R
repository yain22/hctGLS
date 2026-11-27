# Recreate the two-panel CGM sensitivity figure from aggregate analysis files.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
affine <- read.csv(file.path(here, "results", "affine.csv"))
summary_fit <- subset(read.csv(file.path(here, "results", "summaries.csv")), summary == "Response-weighted")
shifts <- read.csv(file.path(here, "results", "nonresponse_shift.csv"))
trial <- subset(affine, method == "Trial-only GLS")
full <- subset(affine, method == "Response-weighted full GLS")

# Under the fixed-gap rule, a(B) = a(0)*s^2/(s^2+B^2). The independent
# full-fit error and residualized gap determine the variance at each B.
bound <- seq(0, 0.50, by = .002)
s <- summary_fit$s_star
a <- full$external_coefficient
retention <- s^2/(s^2+bound^2)
estimate <- trial$estimate + a*retention*summary_fit$adjusted_gap
se <- sqrt(full$se^2 + (a*s*(1-retention))^2)
bias_sd <- abs(a)*retention*bound/se
critical <- vapply(bias_sd, function(u) {
  uniroot(function(c) pnorm(c-u) - pnorm(-c-u) - .95, c(0, u+10), tol = 1e-12)$root
}, numeric(1))
low <- estimate-critical*se
high <- estimate+critical*se
printed <- rbind(full, subset(affine, method == "Fixed-B GLS"))
idx <- vapply(printed$B, function(v) which.min(abs(bound-v)), integer(1))
stopifnot(max(abs(estimate[idx]-printed$estimate), abs(low[idx]-printed$lower),
              abs(high[idx]-printed$upper)) < 1e-9)

teal <- "#12665F"
rust <- "#AE4D24"
ink <- "#242831"
pdf(file.path(here, "borrowing_sensitivity.pdf"), width = 7, height = 3.3,
    title = "Six-month CGM effect estimates under two sensitivity analyses", useDingbats = FALSE)
par(mfrow = c(1, 2), mar = c(4, 4, 1.8, .7), mgp = c(2.35, .65, 0), tcl = -.24,
    las = 1, cex.axis = .82, cex.lab = .88, family = "Helvetica",
    fg = ink, col.axis = ink, col.lab = ink, bty = "l")
plot(bound, estimate, type = "n", ylim = c(-.39,-.11), xlim = c(0,.5), xaxt = "n",
     xlab = "Allowed mean gap B (percentage points)", ylab = "CGM minus control (percentage points)")
axis(1, at = c(0,.1,.25,.50), labels = c("0",".10",".25",".50"))
polygon(c(bound, rev(bound)), c(low, rev(high)), col = "#D7E9E6", border = NA)
lines(bound, low, col = teal, lwd = .8)
lines(bound, high, col = teal, lwd = .8)
abline(h = trial$estimate, col = ink, lty = 2)
lines(bound, estimate, col = teal, lwd = 2.2)
points(printed$B, printed$estimate, pch = 16, cex = .64, col = teal)
mtext("A   Fixed-B GLS", side = 3, adj = 0, font = 2, line = .4, cex = .98)
legend("bottomright", legend = c("Fixed-B estimate", "Trial only"), col = c(teal, ink),
       lty = c(1,2), lwd = c(2,1), bty = "n", cex = .76, inset = c(.02,.01))

plot(0, type = "n", xlim = c(-.25,.25), ylim = c(-.39,-.11), xlab = "Missing minus measured mean change",
     ylab = "CGM minus control (percentage points)", xaxt = "n")
axis(1, at = c(-.25,0,.25), labels = c("-.25","0","+.25"))
abline(v = 0, col = "#CCD0D0", lty = 3)
methods <- c("Response-weighted full GLS", "Fixed-B GLS", "Trial-only GLS")
cols <- c(rust, teal, ink)
for (i in seq_along(methods)) {
  part <- shifts[shifts$method == methods[i], ]
  if (i == 2) part <- part[part$borrowing_B == .1, ]
  lines(part$missing_minus_observed, part$contrast_at_baseline_weights,
        lwd = if (i == 3) 1 else 2, col = cols[i], lty = if (i == 3) 2 else 1)
  if (i != 3) points(part$missing_minus_observed, part$contrast_at_baseline_weights,
                     pch = if (i == 1) 17 else 16, cex = .62, col = cols[i])
}
mtext("B   Registry nonresponse", side = 3, adj = 0, font = 2, line = .4, cex = .98)
legend("topright", legend = c("Full GLS", "Fixed B = .10", "Trial only"), col = cols,
       lty = c(1,1,2), lwd = c(2,2,1), bty = "n", cex = .76, inset = c(.02,.01))
invisible(dev.off())
