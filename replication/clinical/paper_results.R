# Reproduce the eleven clinical estimates and their 95% intervals.
# Rscript paper_results.R [--refit] [output directory]
args <- commandArgs(trailingOnly = TRUE)
refit <- "--refit" %in% args
args <- args[args != "--refit"]
if (length(args) > 1L) stop("Supply at most one output directory.")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
clinical <- dirname(normalizePath(script))
out <- if (length(args)) args[1L] else file.path(clinical, "results")
reference <- file.path(clinical, "reference")
published <- read.csv(file.path(reference, "published_trials.csv"), colClasses = "character")
values <- c("estimate", "lower", "upper")
for (file in c("summaries.R", "gls.R", "test_pool.R"))
  source(file.path(clinical, "..", "..", "R", file))
source(file.path(clinical, "clinical_moments.R"))
fits <- read.csv(file.path(reference, "trial_estimates.csv"), colClasses = "character")
comparators <- c("AIPW", "ACW", "Adaptive lasso")

if (refit) {
  weighted <- subset(read.csv(file.path(out, "full_trial.csv")), target == "Complete trial")
  unit <- subset(read.csv(file.path(out, "full_trial_unweighted.csv")), target == "Complete trial")
  other <- read.csv(file.path(out, "clinical_comparators.csv"))
  inputs <- weighted[is.infinite(weighted$B), ]
  stopifnot(nrow(unit) == 1L, all(other$trial_n == 442L), unit$trial_n == 442L,
            all(other$registry_n == 273L), all(weighted$borrowing_n == 440L))
  recalculated <- rbind(unit[, values], other[match(comparators, other$method), values])
  stopifnot(all(is.finite(as.matrix(recalculated))))
  for (name in values)
    fits[[name]][fits$group == "External-control comparators"] <- sprintf("%.3f", recalculated[[name]])
} else {
  inputs <- read.csv(file.path(reference, "design_moments.csv"))
}

benchmark_dir <- if (refit) out else reference
benchmarks <- read.csv(file.path(benchmark_dir, "rct_benchmarks.csv"))
benchmarks <- benchmarks[match(c("ANOVA", "ANCOVA"), benchmarks$method), ]
stopifnot(all(benchmarks$trial_n == 442L), all(is.finite(benchmarks$estimate)),
          all(benchmarks$se > 0))
benchmarks$lower <- benchmarks$estimate - qnorm(.975) * benchmarks$se
benchmarks$upper <- benchmarks$estimate + qnorm(.975) * benchmarks$se
for (name in values)
  fits[[name]][fits$group == "RCT-only"] <- sprintf("%.3f", benchmarks[[name]])

stopifnot(inputs$trial_n == 442L, inputs$borrowing_n == 440L)
moments <- clinical_moments(inputs)
bounds <- c(0, .25, .50)
fixed <- lapply(bounds, function(B) fixed_interval(gls_fit(moments, method = "fixed", B = B)))
trial_fit <- fixed_interval(gls_fit(moments, method = "trial"))
tap <- test_and_pool(moments, test_level = .50, level = .95)
fits_to_print <- c(fixed, list(trial_fit, unlist(tap[values])))
family <- fits$group == "Design-weighted Borrowing GLS"
for (name in values)
  fits[[name]][family] <- sprintf("%.3f", vapply(fits_to_print, "[[", numeric(1), name))
design <- fits$method == "Design-weighted Borrowing GLS"
labels <- fits$method
labels[design] <- paste0(labels[design], " (B=", fits$B[design], ")")
labels[fits$method == "RCT-only GLS"] <- "RCT-only GLS (B -> infinity)"
cells <- rbind(fits$estimate, sprintf("(%s, %s)", fits$lower, fits$upper))
table <- data.frame(Statistic = c("Estimate", "95% interval"), cells, check.names = FALSE)
names(table)[-1] <- labels
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(table, file.path(out, "table_s5.csv"), row.names = FALSE)
details <- as.data.frame(tap[c("estimate", "lower", "upper", "pooled", "D", "gap_se",
                               "T", "p_value", "test_level", "level", "full_se", "trial_se",
                               "critical", "halfwidth")])
details$se_at_zero_gap <- sqrt(tap_variance(tap, delta = 0))
write.csv(details, file.path(out, "tap_details.csv"), row.names = FALSE)

trial <- data.frame(source = "JDRF", label = labels, fits[values], group = fits$group)
reports <- data.frame(source = "Published randomized trial", label = published$study, published[values],
                      group = "Published randomized trials")
main <- rbind(trial[fits$group == "RCT-only" | family, ], reports)
write.csv(main, file.path(out, "figure_2.csv"), row.names = FALSE)
supp <- rbind(trial, reports)
write.csv(supp, file.path(out, "figure_s12.csv"), row.names = FALSE)
# Keep the earlier output filename for existing replication scripts.
write.csv(supp, file.path(out, "figure_s11.csv"), row.names = FALSE)
