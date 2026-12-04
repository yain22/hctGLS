# Format the nine clinical estimates in Table S5 and the data in both forest plots.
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

if (refit) {
  weighted <- subset(read.csv(file.path(out, "full_trial.csv")), target == "Complete trial")
  unit <- subset(read.csv(file.path(out, "full_trial_unweighted.csv")), target == "Complete trial")
  other <- read.csv(file.path(out, "clinical_comparators.csv"))
  fields <- c("trial_n", values)
  comparators <- c("AIPW", "ACW", "Adaptive lasso")
  estimates <- rbind(weighted[is.infinite(weighted$B), fields], unit[, fields],
                     other[match(comparators, other$method), fields],
                     weighted[match(c(0, .10, .25, .50), weighted$B), fields])
  stopifnot(nrow(estimates) == 9L, all(estimates$trial_n == 442L),
            all(other$registry_n == 273L), all(weighted$borrowing_n == 440L),
            all(is.finite(as.matrix(estimates))))
  fits <- data.frame(method = c("RCT-only GLS", "Unweighted full GLS", comparators,
                                rep("Design-weighted Borrowing GLS", 4L)),
                     B = c("", "0", "", "", "", "0", "0.10", "0.25", "0.50"))
  for (name in values) fits[[name]] <- sprintf("%.3f", estimates[[name]])
} else {
  fits <- read.csv(file.path(reference, "trial_estimates.csv"), colClasses = "character")
}

design <- fits$method == "Design-weighted Borrowing GLS"
labels <- fits$method
labels[design] <- paste0(labels[design], " (B=", fits$B[design], ")")
cells <- rbind(fits$estimate, sprintf("(%s, %s)", fits$lower, fits$upper))
table <- data.frame(Statistic = c("Estimate", "95% interval"), cells, check.names = FALSE)
names(table)[-1] <- labels
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(table, file.path(out, "table_s5.csv"), row.names = FALSE)

trial <- data.frame(source = "JDRF", label = labels, fits[values])
reports <- data.frame(source = "Published randomized trial", label = published$study, published[values])
main <- rbind(trial[fits$method == "RCT-only GLS" | design, ], reports)
write.csv(main, file.path(out, "figure_2.csv"), row.names = FALSE)
write.csv(rbind(trial, reports), file.path(out, "figure_s11.csv"), row.names = FALSE)
