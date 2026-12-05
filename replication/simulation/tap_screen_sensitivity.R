# Sensitivity to the first-stage significance level on the 5,000 two-to-one trials in Table 1.
# Rscript tap_screen_sensitivity.R [output directory] [replicate CSV]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
here <- dirname(normalizePath(script))
source(file.path(here, "..", "..", "R", "test_pool.R"), local=TRUE)
source(file.path(here, "R", "test_pool_fits.R"), local=TRUE)
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[1] else file.path(here, "results", "screen_sensitivity")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
input <- if (length(args) >= 2L) args[2L] else file.path(here, "reference", "paper_replicates.csv.gz")
fits <- read.csv(input)
fits$scenario <- substr(fits$scenario, 1, 2)
fits <- subset(fits, degree == ifelse(scenario=="S2", 2L, 1L) &
               method %in% c("trial_gls", "design_gls"))

summarize_fits <- function(fit) {
    c(replicates=nrow(fit), pool_pct=100*mean(fit$pooled),
      coverage_pct=100*mean(abs(fit$estimate) <= fit$halfwidth),
      mean_width=2*mean(fit$halfwidth), rmse=sqrt(mean(fit$estimate^2)))
}

# Supplementary illustration at the median fitted ratio |xi|.
gaussian_coverage <- function(t, r, h, cutoff) {
    mass <- function(m) pnorm(h-m)-pnorm(-h-m)
    pooled <- (pnorm(cutoff-t)-pnorm(-cutoff-t))*mass(r*t)
    outside <- function(v) dnorm(v)*mass(r*v)
    pooled + integrate(outside, -Inf, -cutoff-t)$value +
        integrate(outside, cutoff-t, Inf)$value
}

# Figure S7 compares all eight levels on the same ten-covariate trials.
# Compare coverage across settings when choosing the primary first-stage level.
screens <- c(.01, .05, .10, .20, .30, .40, .50, .75)
empirical <- gaussian <- vector("list", length(screens))
for (i in seq_along(screens)) {
    alpha <- screens[i]
    tap <- test_pool_fits(fits, test_level=alpha)
    groups <- split(tap, tap$scenario)
    stopifnot(identical(names(groups), paste0("S",0:4)),
              all(vapply(groups, nrow, integer(1)) == 1000L))
    groups$Overall <- tap
    empirical[[i]] <- data.frame(screen_level=alpha, setting=names(groups),
                                 t(vapply(groups, summarize_fits, numeric(5))), row.names=NULL)

    r <- median(tap$ratio)
    h <- tap_critical(r, test_level=alpha)
    cutoff <- qnorm(alpha/2, lower.tail=FALSE)
    coverage <- function(t) gaussian_coverage(t, r, h, cutoff)
    # Search consecutive unit intervals and check the large-gap limit separately.
    breaks <- 0:ceiling(cutoff+8)
    minima <- lapply(seq_len(length(breaks)-1L), function(j)
                     optimize(coverage, breaks[c(j,j+1L)], tol=1e-7))
    worst <- minima[[which.min(vapply(minima, function(v) v$objective, numeric(1)))]]
    tail_limit <- 2*pnorm(h/sqrt(1+r^2))-1
    gaussian[[i]] <- data.frame(screen_level=alpha, median_ratio=r,
        zero_gap_coverage_pct=100*coverage(0),
        least_favourable_abs_t=if (tail_limit < worst$objective) Inf else worst$minimum,
        minimum_coverage_pct=100*min(tail_limit,worst$objective),
        large_gap_coverage_pct=100*tail_limit)
}
empirical <- do.call(rbind, empirical)
by_setting <- subset(empirical, setting != "Overall")
max_departure <- tapply(abs(by_setting$coverage_pct - 95), by_setting$screen_level, max)
cat("First-stage level minimizing the largest absolute coverage departure:",
    names(which.min(max_departure)), "\n")
write.csv(empirical, file.path(out, "tap_screen_sensitivity.csv"), row.names=FALSE)
write.csv(do.call(rbind, gaussian), file.path(out, "tap_screen_gaussian.csv"), row.names=FALSE)
