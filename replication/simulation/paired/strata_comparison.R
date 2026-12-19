# Paired comparison using the same three baseline strata and external controls for both fits.
# Rscript strata_comparison.R [replicates] [workers] [implementation_directory] [output_directory]
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
replicates <- if (length(args)) as.integer(args[1]) else 1000L
workers <- if (length(args) > 1L) as.integer(args[2]) else 1L
impl <- if (length(args) > 2L) args[3] else dirname(here)
out <- if (length(args) > 3L) args[4] else file.path(here, "strata_results")
impl <- normalizePath(impl, winslash = "/", mustWork = TRUE)
stopifnot(replicates >= 1L, workers >= 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(here, "strata_samples.R"))
source(file.path(here, "strata_tap.R"))
source(file.path(here, "..", "..", "..", "R", "test_pool.R"))

load_methods <- function(impl) {
  source(file.path(impl, "R", "gls_methods.R"), local = .GlobalEnv)
  source(file.path(impl, "R", "gao_methods.R"), local = .GlobalEnv)
  gao_load_official(file.path(impl, "..", "..", "inst", "vendor", "SelectiveIntegrative"))
}

fit_study <- function(j) {
  draws <- strata_samples(j)
  external <- draws$external
  n <- nrow(draws$trials[[1L]])
  nt <- sum(draws$trials[[1L]]$A)
  nc <- n - nt
  basis <- study_basis(external, degree = 2L)
  formula <- as.formula(paste("Y ~ A * (", paste(basis, collapse = " + "), ")"))
  de <- official$dataInput(external, formula, A ~ 1)
  rows <- lapply(names(draws$trials), function(setting) {
    trial <- draws$trials[[setting]]
    moments <- moment_stack(trial, external, degree = 2L)
    trial_only <- gls_estimate(moments, trial_only = TRUE)
    gls <- gls_estimate(moments, B = .25)
    full <- gls_estimate(moments)
    dr <- official$dataInput(trial, formula, A ~ 1)
    warnings <- character()
    fit <- withCallingHandlers(official$srEC(dr, de, ps.rct = rep(nt/n, n), method = "glm",
                            rct.trControl = training, ec.trControl = training,
                            nu.vector = c(1, 2), min.lambda = NULL),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    selected <- fit$subset.idx
    stopifnot(!anyDuplicated(selected), all(selected %in% seq_len(nrow(external))))
    lasso <- if (length(selected)) fit$acw.lasso else fit$aipw
    # Preserve the upstream combined fit for the historical archive. Both paper tables use acw.lasso.
    # In this one-source design acw.final reuses the lasso score variance as its cross-covariance.
    combined <- if (length(selected)) fit$acw.final else fit$aipw
    count <- tabulate(external$X1[selected] + 2L, nbins = 3L)
    available <- tabulate(external$X1 + 2L, nbins = 3L)
    estimate <- c(gls["estimate"], lasso$tau.hat, combined$tau.hat, trial_only["estimate"], full["estimate"])
    halfwidth <- c(gls["halfwidth"], qnorm(.975)*lasso$sd.hat, qnorm(.975)*combined$sd.hat,
                   trial_only["halfwidth"], full["halfwidth"])
    stopifnot(all(is.finite(estimate[ c(1L, 2L, 4L) ])),
              all(is.finite(halfwidth[ c(1L, 2L, 4L) ])),
              all(halfwidth[ c(1L, 2L, 4L) ] > 0))
    data.frame(replicate = j, setting = setting,
               method = c("fixed_GLS", "acw.lasso", "acw.final", "trial_GLS", "full_GLS"),
               gap_z = adjusted_control_gap(moments)[["z"]],
               estimate = unname(estimate), halfwidth = unname(halfwidth),
               n_minus = available[1], n_middle = available[2], n_plus = available[3],
               select_minus = count[1], select_middle = count[2], select_plus = count[3],
               warnings = paste(unique(warnings), collapse = " | "))
  })
  do.call(rbind, rows)
}

run_studies <- function() {
  if (workers == 1L) {
    official <<- load_methods(impl)
    training <<- caret::trainControl(method = "none")
    return(lapply(seq_len(replicates), fit_study))
  }
  cluster <- parallel::makeCluster(min(workers, replicates))
  on.exit(parallel::stopCluster(cluster))
  parallel::clusterExport(cluster, c("impl", "load_methods", "fit_study", "strata_samples"))
  parallel::clusterEvalQ(cluster, {
    official <- load_methods(impl)
    training <- caret::trainControl(method = "none")
    NULL
  })
  parallel::parLapply(cluster, seq_len(replicates), fit_study)
}

draws <- do.call(rbind, run_studies())
draws <- append_paired_tap(draws)
stopifnot(nrow(draws) == 24L * replicates)
con <- gzfile(file.path(out, "strata_draws.csv.gz"), "wt")
write.csv(draws, con, row.names = FALSE)
close(con)
