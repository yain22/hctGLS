scenarios <- c("S0_covariates", "S1_external_selection", "S2_projection",
               "S3_trial_selection", "S4_shared_selection")

fit_replication <- function(scenario_id, replicate_id, official) {
  scenario <- scenarios[scenario_id]
  set.seed(20261119L + scenario_id * 100000L + replicate_id)
  trial <- sample_source(300L, scenario, "trial")
  trial$A <- sample(rep(0:1, c(100L, 200L)))
  external <- sample_source(1000L, scenario, "external")
  trial$X2 <- trial$X^2
  external$X2 <- external$X^2
  degrees <- if (scenario == "S2_projection") 1:2 else 1L

  fits <- lapply(degrees, function(degree) {
    basis <- c("X", "X2")[seq_len(degree)]
    weighted <- moment_stack(trial, external, degree, TRUE)
    raw <- moment_stack(trial, external, degree, FALSE)
    fixed <- rbind(trial_gls = gls_estimate(weighted, trial_only = TRUE),
                   raw_gls = gls_estimate(raw),
                   design_gls = gls_estimate(weighted),
                   design_gls_B05 = gls_estimate(weighted, B = .5))
    baseline <- gao_paper_acw(trial, external, basis, e = mean(trial$A))
    official_fits <- gao_official(trial, external, official, basis, e = mean(trial$A))
    selected <- official_fits[official_fits$method == "Gao_official_acw.lasso", ]
    aipw <- fit_aipwr(trial, external, degree)
    adaptive <- penalty_point_estimates(weighted)

    ordinary <- data.frame(
      method = c(rownames(fixed), "AIPW_R", baseline$method, selected$method),
      estimate = c(fixed[, "estimate"], aipw[["estimate"]], baseline$estimate, selected$estimate),
      halfwidth = c(fixed[, "halfwidth"], aipw[["halfwidth"]],
                    qnorm(.975) * c(baseline$se, selected$se)),
      retention = c(rep(NA_real_, 5L), 1, selected$retained),
      sigma0 = NA_real_, critical_r_upper = NA_real_, critical_b_upper = NA_real_,
      row.names = NULL)
    nonlinear <- data.frame(method = adaptive$method, estimate = adaptive$estimate,
                            halfwidth = NA_real_, retention = NA_real_, sigma0 = adaptive$sigma0,
                            critical_r_upper = adaptive$critical_r_upper,
                            critical_b_upper = adaptive$critical_b_upper)
    cbind(scenario = substr(scenario,1,2), degree = degree, rep = replicate_id,
          rbind(ordinary, nonlinear))
  })
  do.call(rbind, fits)
}

simulate_scenario <- function(job) {
  do.call(rbind, lapply(job$ids, function(id) fit_replication(job$scenario, id, official)))
}

load_simulation <- function(root) {
  for (name in c("gls_methods.R", "aipwr_methods.R", "penalty_methods.R",
                 "gao_methods.R", "study.R"))
    sys.source(file.path(root, "R", name), envir = .GlobalEnv)
  gao_load_official(file.path(root, "..", "..", "inst", "vendor", "SelectiveIntegrative"))
}
