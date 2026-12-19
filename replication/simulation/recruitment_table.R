# Reproduce Table 1 and Table S3 from simulated estimates and interval half-widths.
# Rscript recruitment_table.R [fits.csv.gz] [output directory] [RCT benchmarks.csv.gz]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
source(file.path(here, "..", "..", "R", "test_pool.R"), local=TRUE)
source(file.path(here, "R", "test_pool_fits.R"), local=TRUE)
args <- commandArgs(trailingOnly = TRUE)
reference <- file.path(here, "reference")
input <- if (length(args)) args[1] else file.path(reference, "paper_replicates.csv.gz")
out <- if (length(args) >= 2L) args[2] else file.path(here, "results", "informative_sampling")
benchmark_input <- if (length(args) >= 3L) args[3] else file.path(reference, "rct_benchmarks.csv.gz")

methods <- c("trial_gls", "raw_gls", "AIPW_R", "Gao_paper_ACW", "Gao_official_acw.lasso",
             "design_gls", "design_gls_B025", "design_gls_B05", "test_and_pool")
labels <- c("RCT-only GLS", "Unweighted full GLS", "AIPW", "ACW", "Adaptive lasso",
            "Design-weighted B=0", "Design-weighted B=0.25", "Design-weighted B=0.50", "TAP")
metrics <- c("Bias", "RMSE", "Coverage", "Width")
key <- c("scenario", "degree", "rep", "method")
read_fits <- function(path) {
  x <- read.csv(path)
  if (!"rct_joint_variance" %in% names(x)) {
    # Historical trial-only half-widths were computed from the joint GLS covariance.
    x$rct_joint_variance <- ifelse(x$method=="trial_gls", (x$halfwidth/qnorm(.975))^2, NA_real_)
  }
  if (!"gap_z" %in% names(x)) x$gap_z <- NA_real_
  x <- x[c(key, "estimate", "halfwidth", "rct_joint_variance", "gap_z")]
  x$scenario <- substr(x$scenario, 1, 2)
  x[x$method %in% methods, ]
}

fits <- read_fits(input)
missing <- setdiff("design_gls_B025", fits$method)
if (length(missing)) {
  # Pair the earlier archive with its separately fitted 0.25-bound results.
  if (length(args)) {
    anchor <- function(x) {
      x <- x[x$method %in% c("trial_gls", "design_gls", "design_gls_B05"), ]
      x[order(x$scenario, x$degree, x$rep, x$method), ]
    }
    supplied <- anchor(fits)
    original <- anchor(read_fits(file.path(reference, "replicates.csv.gz")))
    if (!isTRUE(all.equal(supplied[key], original[key], check.attributes = FALSE)) ||
        !isTRUE(all(abs(supplied$estimate - original$estimate) <= 1e-9)) ||
        !isTRUE(all(abs(supplied$halfwidth - original$halfwidth) <= 1e-9)))
      stop("The supplied fits do not match the archived bounded replicates.")
  }
  extra <- read_fits(file.path(reference, "bounded_replicates.csv.gz"))
  fits <- rbind(fits, extra[extra$method %in% missing, ])
}
tap <- test_pool_fits(fits, test_level = .50)
given <- fits[fits$method == "test_and_pool", ]
if (nrow(given)) {
  compare <- c(key, "estimate", "halfwidth")
  verified <- merge(given[compare], tap[compare], by=key, all=TRUE)
  stopifnot(!anyNA(verified), max(abs(verified$estimate.x-verified$estimate.y)) < 1e-9,
            max(abs(verified$halfwidth.x-verified$halfwidth.y)) < 1e-8)
}
tap$rct_joint_variance <- NA_real_
tap$gap_z <- NA_real_
fits <- rbind(fits[fits$method != "test_and_pool", ], tap[names(fits)])
stopifnot(!anyDuplicated(fits[key]), all(is.finite(fits$estimate)),
          all(is.finite(fits$halfwidth)), all(fits$halfwidth > 0))

settings <- c("S0", "S1", "S2", "S2", "S3", "S4")
degrees <- c(1, 1, 1, 2, 1, 1)
groups <- c("S0", "S1", "S2 linear", "S2 quadratic", "S3", "S4")
summaries <- tables <- vector("list", length(groups))
for (i in seq_along(groups)) {
  cell <- fits[fits$scenario == settings[i] & fits$degree == degrees[i], ]
  values <- vapply(methods, function(method) {
    z <- cell[cell$method == method, ]
    stopifnot(identical(sort(z$rep), seq_len(1000L)))
    # The true treatment effect is zero in all five settings.
    c(mean(z$estimate), sqrt(mean(z$estimate^2)),
      100 * mean(abs(z$estimate) <= z$halfwidth), 2 * mean(z$halfwidth))
  }, numeric(4))
  summaries[[i]] <- data.frame(setting = groups[i], method = methods, bias = values[1, ],
                               rmse = values[2, ], coverage = values[3, ], mean_width = values[4, ])
  display <- values
  for (k in seq_along(metrics)) {
    v <- values[k, ]
    if (metrics[k] != "Coverage") v[abs(v) < 0.0005] <- 0
    display[k, ] <- sprintf(if (metrics[k] == "Coverage") "%.1f" else "%.3f", v)
  }
  colnames(display) <- labels
  tables[[i]] <- data.frame(Setting = settings[i], Metric = metrics, display, check.names = FALSE)
}

dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, summaries), file.path(out, "six_cell_performance.csv"), row.names = FALSE)
selection <- aggregate(pooled ~ scenario + degree, tap, function(p) 100*mean(p))
names(selection)[3L] <- "full_borrowing_percent"
write.csv(selection, file.path(out, "test_and_pool_selection.csv"), row.names=FALSE)
write_table <- function(table, csv, tex) {
  write.csv(table, file.path(out, csv), row.names = FALSE)
  rows <- character(nrow(table))
  for (i in seq_along(rows)) {
    group <- if (table$Metric[i] == "Bias") table[i, 1] else ""
    numbers <- paste0("\\(", unlist(table[i, -(1:2)], use.names = FALSE), "\\)")
    gap <- if (table$Metric[i] == "Width" && i < nrow(table)) "[3pt]" else ""
    rows[i] <- paste0(paste(c(group, table$Metric[i], numbers), collapse = " & "), "\\\\", gap)
  }
  writeLines(rows, file.path(out, tex))
}
main <- do.call(rbind, tables[c(1, 2, 4, 5, 6)])
# Pair the randomized regression benchmarks to the same trial and primary basis.
bench <- read.csv(benchmark_input)
id <- c("scenario", "degree", "rep")
rct <- subset(fits, method == "trial_gls" & degree == ifelse(scenario == "S2", 2L, 1L))
paired <- merge(rct[c(id,"estimate")], bench, by=id, all=TRUE)
stopifnot(nrow(paired) == nrow(rct), !anyDuplicated(bench[id]), !anyNA(paired),
          all(abs(paired$estimate - paired$rct_estimate) < 1e-9))
for (m in c("ANOVA","ANCOVA")) {
  result <- lapply(unique(main$Setting), function(setting) {
    z <- paired[paired$scenario == setting, ]
    estimate <- z[[m]]
    half <- z[[paste0(m,"_halfwidth")]]
    v <- c(mean(estimate), sqrt(mean(estimate^2)), 100*mean(abs(estimate) <= half), 2*mean(half))
    v[metrics != "Coverage" & abs(v) < .0005] <- 0
    sprintf(c("%.3f", "%.3f", "%.1f", "%.3f"), v)
  })
  main[[m]] <- unlist(result, use.names=FALSE)
}
main <- main[c("Setting","Metric","ANOVA","ANCOVA",labels[-1L])]
write_table(main, "table_1.csv", "design_results.tex")
basis <- do.call(rbind, tables[3:4])
names(basis)[1] <- "Basis"
basis$Basis <- rep(c("Linear", "Quadratic"), each = 4)
basis <- basis[c("Basis","Metric",labels[c(2:8,1,9)])]
write_table(basis, "table_s3.csv", "design_basis_results.tex")

# Pair estimates by replicate to reproduce the comparisons in the text.
ordered_fit <- function(scenario, degree, method) {
  x <- fits[fits$scenario == scenario & fits$degree == degree & fits$method == method, ]
  x[order(x$rep), ]
}
main_cells <- c(1, 2, 4, 5, 6)
# Use the ratio of mean widths and retain the covariance within each trial.
widths <- lapply(main_cells, function(i) {
  setting <- settings[i]
  fixed <- ordered_fit(setting, degrees[i], "design_gls_B05")
  trial <- ordered_fit(setting, degrees[i], "trial_gls")
  a <- bench[bench$scenario == setting & bench$degree == degrees[i], ]
  a <- a[order(a$rep), ]
  stopifnot(identical(fixed$rep, trial$rep), identical(fixed$rep, a$rep))
  u <- 2 * fixed$halfwidth
  compare <- function(v, reference) {
    ratio <- mean(u) / mean(v)
    influence <- (u - ratio * v) / mean(v)
    data.frame(setting, reference, fixed_width = mean(u), reference_width = mean(v),
               ratio, reduction_pct = 100 * (1 - ratio),
               mcse_pp = 100 * sd(influence) / sqrt(length(v)))
  }
  rbind(compare(2 * a$ANCOVA_halfwidth, "ANCOVA"),
        compare(2 * trial$halfwidth, "trial_GLS"))
})
write.csv(do.call(rbind, widths), file.path(out, "paired_widths.csv"), row.names = FALSE)

borrowing <- lapply(main_cells, function(i) {
  scenario <- settings[i]
  degree <- degrees[i]
  rct <- ordered_fit(scenario, degree, "trial_gls")$estimate
  full_adjustment <- ordered_fit(scenario, degree, "design_gls")$estimate - rct
  defined <- abs(full_adjustment) > 1e-12
  bounds <- c(design_gls_B025 = 0.25, design_gls_B05 = 0.50)
  do.call(rbind, lapply(names(bounds), function(method) {
    estimate <- ordered_fit(scenario, degree, method)$estimate
    data.frame(setting = scenario, B = bounds[[method]], n_defined = sum(defined),
               mean_retained_share = mean((estimate - rct)[defined] / full_adjustment[defined]),
               rmse_reduction_percent = 100 * (1 - sqrt(mean(estimate^2) / mean(rct^2))))
  }))
})
write.csv(do.call(rbind, borrowing), file.path(out, "bounded_adjustment.csv"), row.names = FALSE)

coverage_change <- function(setting, comparison, before, after) {
  stopifnot(identical(before$rep, after$rep))
  covered <- function(x) as.integer(abs(x$estimate) <= x$halfwidth)
  change <- 100 * (covered(after) - covered(before))
  data.frame(setting, comparison, change_pp = mean(change), mcse_pp = sd(change) / sqrt(length(change)))
}
changes <- lapply(c("S1", "S4"), function(s)
  coverage_change(s, "Design-weighted minus unweighted full GLS",
                  ordered_fit(s, 1, "raw_gls"), ordered_fit(s, 1, "design_gls")))
changes[[3L]] <- coverage_change("S2", "Quadratic minus linear design-weighted full GLS",
                                 ordered_fit("S2", 1, "design_gls"), ordered_fit("S2", 2, "design_gls"))
write.csv(do.call(rbind, changes), file.path(out, "paired_coverage_changes.csv"), row.names = FALSE)
