# Run from the repository root after reproduce_tables.R.
# Character comparisons preserve the precision printed in the manuscript.
read_table <- function(directory, table) {
  read.csv(file.path(directory, paste0(table, ".csv")), colClasses = "character",
           check.names = FALSE)
}
actual <- file.path("results", "tables")
published <- file.path("replication", "simulation", "tests", "published")
for (table in c("table_1", "table_s3", "table_s4", "table_s4b")) {
  if (!identical(read_table(actual, table), read_table(published, table)))
    stop("Published rows or displayed precision differ in ", table)
}

# S4b uses sample standard deviations of paired coverage indicators.
ext <- read.csv("replication/simulation/reference/strata_50000.csv")
with(ext, {
  mcse <- function(pct) sqrt(pct * (100 - pct) / (n - 1))
  stopifnot(all(n == 50000L), identical(original_trial, c(92.6, 92.4, 92.3, 92.8)),
            max(abs(gain - (fixed - trial))) < 1e-10,
            max(abs(fixed_mcse - mcse(fixed))) < 1e-10,
            max(abs(trial_mcse - mcse(trial))) < 1e-10,
            max(abs(calibration_gain - (fixed - ordinary))) < 1e-10)
  # For paired indicators (F,T), (F-T)^2 indicates a discordant trial.
  discordant <- n * ((n - 1) * gain_mcse^2 + gain^2) / 10000
  only_fixed <- (discordant + n * gain / 100) / 2
  only_trial <- (discordant - n * gain / 100) / 2
  stopifnot(all(only_fixed >= 0), all(only_trial >= 0),
            max(abs(only_fixed - round(only_fixed))) < 1e-7,
            max(abs(only_trial - round(only_trial))) < 1e-7)
})

widths <- read_table(actual, "paired_widths")
stopifnot(identical(widths$setting, rep(paste0("S", 0:4), each = 2L)),
          identical(widths$reference, rep(c("ANCOVA", "trial_GLS"), 5L)),
          identical(round(as.numeric(widths$reduction_pct), 2),
                    c(3.84, .82, 3.82, .81, 4.04, .81, 3.72, .72, 3.65, .68)),
          all(as.numeric(widths$mcse_pp) > 0))

# Table 1 uses the quadratic fit for setting S2.
main <- read_table(actual, "table_1")
basis <- read_table(actual, "table_s3")
shared <- setdiff(intersect(names(main),names(basis)),"Metric")
stopifnot(all(main[main$Setting == "S2", shared] == basis[basis$Basis == "Quadratic", shared]))

# Replay both S2 bases on one archived trial. This also checks that X2 is a
# second measured covariate and the additional term is the square of X1.
source("replication/simulation/R/gls_methods.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(42000000L + 30000L + 1L)
trial <- sample_source(450L, "S2_projection", "trial")
trial$A <- sample(rep(0:1, c(150L, 300L)))
external <- sample_source(1000L, "S2_projection", "external")
archive <- read.csv("replication/simulation/reference/paper_replicates.csv.gz")
stopifnot(identical(study_basis(trial),paste0("X",1:10)),
          identical(study_basis(external,2L),c(paste0("X",1:10),"X1_sq")),
          !isTRUE(all.equal(trial$X2,trial$X1^2)), identical(trial$X1_sq,trial$X1^2))
for (k in 1:2) {
  full <- gls_estimate(moment_stack(trial,external,k))
  saved <- subset(archive, scenario == "S2" & degree == k & rep == 1L & method == "design_gls")
  stopifnot(nrow(saved) == 1L, abs(saved$estimate - full[["estimate"]]) < 1e-10,
            abs(saved$halfwidth - full[["halfwidth"]]) < 1e-10)
  trial_row <- subset(archive, scenario == "S2" & degree == k & rep == 1L & method == "trial_gls")
  rct <- gls_estimate(moment_stack(trial, external, k), trial_only = TRUE)
  stopifnot(nrow(trial_row) == 1L, abs(rct[["estimate"]] - trial_row$estimate) < 1e-10,
            abs(rct[["halfwidth"]] - trial_row$halfwidth) < 1e-10,
            abs(rct[["se"]]^2 - trial_row$rct_joint_variance) < 1e-10)
}

# Independently recover both benchmark coefficients and their HC2 half-widths
# in the first S0 trial and the first S2 trial with its quadratic term.
bench <- read.csv("replication/simulation/reference/rct_benchmarks.csv.gz")
for (s in c(1L, 3L)) {
  setting <- c("S0_covariates", "S1_external_selection", "S2_projection")[s]
  set.seed(42000000L + s * 10000L + 1L)
  d <- sample_source(450L, setting, "trial")
  d$A <- sample(rep(0:1, c(150L, 300L)))
  ref <- bench[bench$scenario == substr(setting, 1L, 2L) & bench$rep == 1L, ]
  treated <- d$Y[d$A == 1L]
  control <- d$Y[d$A == 0L]
  se <- sqrt(var(treated) / length(treated) + var(control) / length(control))
  covariates <- study_basis(d, if (s == 3L) 2L else 1L)
  # Partialling out the covariates leaves a single treatment regressor r.
  r <- residuals(lm(reformulate(covariates, "A"), data = d))
  fit <- lm(reformulate(c("A", covariates), "Y"), data = d)
  coef_ancova <- sum(r * d$Y) / sum(r^2)
  se_ancova <- sqrt(sum((r * residuals(fit))^2 / (1 - hatvalues(fit)))) / sum(r^2)
  stopifnot(nrow(ref) == 1L, abs(mean(treated) - mean(control) - ref$ANOVA) < 1e-10,
            abs(qnorm(.975) * se - ref$ANOVA_halfwidth) < 1e-10,
            abs(coef_ancova - ref$ANCOVA) < 1e-10,
            abs(qnorm(.975) * se_ancova - ref$ANCOVA_halfwidth) < 1e-10)
}

# New and historical archive formats give TAP the same joint GLS scales.
source("R/test_pool.R")
source("replication/simulation/R/test_pool_fits.R")
pair <- subset(archive, scenario == "S2" & degree == 2L & rep <= 3L &
               method %in% c("trial_gls", "design_gls"))
historical <- pair
trial <- historical$method == "trial_gls"
historical$halfwidth[trial] <- qnorm(.975) * sqrt(historical$rct_joint_variance[trial])
historical$rct_joint_variance <- NULL
stopifnot(identical(test_pool_fits(pair), test_pool_fits(pair, test_level=.50)),
          isTRUE(all.equal(test_pool_fits(pair), test_pool_fits(historical),
                           tolerance = 1e-10)),
          isTRUE(all.equal(test_pool_fits(pair, .20), test_pool_fits(historical, .20),
                           tolerance = 1e-10)))

# A gap orthogonal to the trial contrast still determines which branch is selected.
# The two fitted treatment contrasts alone cannot recover that decision.
source("replication/simulation/paired/strata_tap.R")
stack <- list(H = rbind(c(1,0),c(0,1),c(0,1)), Z = c(2,1,4),
              V = rbind(c(1,0,0),c(0,1,1),c(0,1,2)))
gap <- adjusted_control_gap(stack)
stopifnot(isTRUE(all.equal(unname(gap), c(3,1))))
one <- data.frame(scenario="S0", degree=1L, rep=1L, method=c("trial_gls","design_gls"),
                  estimate=1, halfwidth=qnorm(.975)*sqrt(2), gap_z=c(NA_real_,gap[["z"]]))
rejected <- test_pool_fits(one)
one$gap_z[2] <- 0
accepted <- test_pool_fits(one)
one$gap_z <- NULL
stopifnot(!rejected$pooled, accepted$pooled, accepted$estimate == rejected$estimate,
          accepted$halfwidth == rejected$halfwidth,
          inherits(try(test_pool_fits(one), silent=TRUE), "try-error"),
          !paired_tap(1, 1, sqrt(2), sqrt(2), gap_z=3)$pooled,
          inherits(try(paired_tap(1, 1, sqrt(2), sqrt(2)), silent=TRUE), "try-error"))
