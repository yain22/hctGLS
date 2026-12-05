# Rscript refit_rct_benchmarks.R [workers] [output.csv.gz]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
here <- dirname(normalizePath(script))
impl <- file.path(here, "R")
source(file.path(impl, "gls_methods.R"))
source(file.path(impl, "rct_benchmarks.R"))
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1L]) else 1L
stopifnot(is.finite(workers), workers > 0L)
output <- if (length(args) >= 2L) args[2L] else file.path(here, "results", "informative_sampling", "rct_benchmarks.csv.gz")
settings <- c("S0_covariates", "S1_external_selection", "S2_projection", "S3_trial_selection", "S4_shared_selection")

run_setting <- function(s) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  degree <- if (s == 3L) 2L else 1L
  draws <- vapply(seq_len(1000L), function(i) {
    set.seed(42000000L + s * 10000L + i)
    trial <- sample_source(450L, settings[s], "trial")
    trial$A <- sample(rep(0:1, c(150L, 300L)))
    fit <- rct_benchmarks(trial, study_basis(trial, degree))
    # The archived RCT-only GLS estimate checks that both files refer to the same simulated trial.
    external <- sample_source(1000L, settings[s], "external")
    rct <- gls_estimate(moment_stack(trial, external, degree), trial_only = TRUE)
    c(rct_estimate = unname(rct["estimate"]), ANOVA = fit["ANOVA", "estimate"],
      ANOVA_halfwidth = qnorm(.975) * fit["ANOVA", "se"], ANCOVA = fit["ANCOVA", "estimate"],
      ANCOVA_halfwidth = qnorm(.975) * fit["ANCOVA", "se"])
  }, numeric(5))
  data.frame(scenario = substr(settings[s], 1, 2), degree = degree,
             rep = seq_len(ncol(draws)), t(draws), row.names = NULL)
}
if (workers == 1L) {
  results <- lapply(seq_along(settings), run_setting)
} else {
  cl <- parallel::makeCluster(min(workers, length(settings)))
  parallel::clusterExport(cl, c("settings", "impl", "run_setting"))
  parallel::clusterEvalQ(cl, {
    source(file.path(impl, "gls_methods.R"))
    source(file.path(impl, "rct_benchmarks.R"))
    NULL
  })
  results <- tryCatch(parallel::parLapply(cl, seq_along(settings), run_setting),
                      finally = parallel::stopCluster(cl))
}
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
con <- if (endsWith(output, ".gz")) gzfile(output, "wt") else file(output, "wt")
tryCatch(write.csv(do.call(rbind, results), con, row.names = FALSE), finally = close(con))
