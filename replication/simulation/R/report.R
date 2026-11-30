complete_intervals <- function(fits, critical, out) {
  # Cell indices are integers, even when decimal endpoints have different print precision.
  key <- function(data) paste(data$method, round(data$critical_r_upper / .025),
                              round(data$critical_b_upper / .25), sep = "/")
  active <- is.finite(fits$sigma0)
  stopifnot(!anyDuplicated(key(critical)))
  rows <- match(key(fits[active, ]), key(critical))
  if (anyNA(rows))
    stop("New critical cells found. Run Rscript calibration.R and then finalize.R as in the README.")
  fits$halfwidth[active] <- fits$sigma0[active] * critical$critical_value[rows]
  stopifnot(all(is.finite(fits$estimate)), all(is.finite(fits$halfwidth)), all(fits$halfwidth > 0))
  cols <- c("scenario", "degree", "rep", "method", "estimate", "halfwidth", "retention")
  write.csv(fits[cols], file.path(out, "replicates.csv"), row.names = FALSE)
}

summarize_results <- function(data, out) {
  mcse <- function(x) sd(x) / sqrt(length(x))
  cells <- split(data, interaction(data$scenario, data$degree, drop = TRUE))
  method_set <- c("trial_gls", "raw_gls", "AIPW_R", "Gao_paper_ACW", "Gao_official_acw.lasso",
                  "design_gls", "design_gls_B05", "design_REML", "design_REML_95",
                  "design_L1_1345", "design_L1_196", "design_L1_EB")
  stopifnot(all(is.finite(data$estimate)), all(is.finite(data$halfwidth)), all(data$halfwidth > 0))
  groups <- list()
  retained <- list()
  expected_reps <- seq_len(max(data$rep))
  stopifnot(length(expected_reps) >= 2L,
            setequal(unique(paste(data$scenario, data$degree)),
                     c("S0 1", "S1 1", "S2 1", "S2 2", "S3 1", "S4 1")))
  for (cell in cells) {
    ordered <- function(method) {
      d <- cell[cell$method == method, ]
      d <- d[order(d$rep), ]
      stopifnot(identical(as.integer(d$rep), expected_reps))
      d
    }
    stopifnot(setequal(unique(cell$method), method_set))
    trial <- ordered("trial_gls")
    full <- ordered("design_gls")
    trial_cover <- abs(trial$estimate) <= trial$halfwidth
    for (method in method_set) {
      d <- ordered(method)
      est <- d$estimate
      hw <- d$halfwidth
      cover <- abs(est) <= hw
      rmse <- sqrt(mean(est^2))
      mse_diff <- est^2 - trial$estimate^2
      cov_diff <- as.integer(cover) - as.integer(trial_cover)
      groups[[length(groups)+1L]] <- data.frame(
        scenario=d$scenario[1], degree=d$degree[1], method=method, replicates=nrow(d),
        bias=mean(est), rmse=rmse, coverage=mean(cover), width=mean(2*hw),
        bias_mcse=mcse(est), rmse_mcse=mcse(est^2)/(2*rmse),
        coverage_mcse=mcse(as.integer(cover)), width_mcse=mcse(2*hw),
        mse_difference_vs_trial=mean(mse_diff), mse_difference_mcse=mcse(mse_diff),
        coverage_difference_vs_trial=mean(cov_diff), coverage_difference_mcse=mcse(cov_diff),
        lower_limit_positive_null=mean(est > hw),
        lower_limit_positive_at_025=mean(est+.25 > hw),
        lower_limit_positive_at_05=mean(est+.5 > hw))
      if (method %in% c("design_gls_B05","design_REML","design_REML_95",
                        "design_L1_1345","design_L1_196","design_L1_EB")) {
        denominator <- full$estimate - trial$estimate
        defined <- abs(denominator) > 1e-12
        fraction <- (est[defined] - trial$estimate[defined]) / denominator[defined]
      } else if (method == "Gao_official_acw.lasso") {
        fraction <- d$retention[is.finite(d$retention)]
      } else next
      n_defined <- length(fraction)
      retained[[length(retained)+1L]] <- data.frame(scenario=d$scenario[1],
        degree=d$degree[1], method=method,
        mean_fraction=if (n_defined) mean(fraction) else NA_real_,
        mcse=if (n_defined >= 2L) mcse(fraction) else NA_real_,
        replicates_defined=n_defined, replicates_undefined=nrow(d) - n_defined)
    }
  }
  performance <- do.call(rbind, groups)
  write.csv(performance[order(performance$scenario, performance$degree,
                              match(performance$method, method_set)), ],
            file.path(out, "performance.csv"), row.names=FALSE)
  fractions <- do.call(rbind, retained)
  write.csv(fractions[order(fractions$scenario, fractions$degree, fractions$method), ],
            file.path(out, "retention.csv"), row.names=FALSE)

  # Each difference uses the same generated patients, including both bases fitted in S2.
  contrasts <- data.frame(
    scenario = c("S0","S1","S2","S3","S3","S4","S0"),
    degree_a = c(1,1,2,1,1,1,1), degree_b = 1L,
    method_a = c("design_gls","design_gls","design_gls","design_REML",
                 "design_gls_B05","raw_gls","Gao_official_acw.lasso"),
    method_b = c("trial_gls","raw_gls","design_gls","design_gls","trial_gls",
                 "design_gls","trial_gls"))
  pairs <- lapply(seq_len(nrow(contrasts)), function(i) {
    contrast <- contrasts[i, ]
    get_fit <- function(degree, method) {
      d <- data[data$scenario == contrast$scenario & data$degree == degree & data$method == method, ]
      d[order(d$rep), ]
    }
    a <- get_fit(contrast$degree_a, contrast$method_a)
    b <- get_fit(contrast$degree_b, contrast$method_b)
    stopifnot(identical(a$rep, b$rep))
    mse <- a$estimate^2 - b$estimate^2
    cov <- as.integer(abs(a$estimate) <= a$halfwidth) - as.integer(abs(b$estimate) <= b$halfwidth)
    width <- 2 * (a$halfwidth - b$halfwidth)
    cbind(contrast, data.frame(delta_mse=mean(mse), mcse_mse=mcse(mse),
                               delta_coverage=mean(cov), mcse_coverage=mcse(cov),
                               delta_width=mean(width), mcse_width=mcse(width)))
  })
  write.csv(do.call(rbind, pairs), file.path(out, "paired.csv"), row.names=FALSE)
}
