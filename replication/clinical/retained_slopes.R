# Sampling uncertainty from estimating the two retained-arm residualization slopes.
# Rscript replication/clinical/retained_slopes.R cohort.rds aggregate_results.csv
# Alternatively supply trial.zip, registry.zip, and the output CSV.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 2L) {
  cohort <- readRDS(args[1])
} else if (length(args) == 3L) {
  here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
  adapter <- file.path(here, "cohort")
  builder <- file.path(adapter, "cohort_6m.R")
  source(builder)
  cohort <- load_cgm_hct_6m_cohorts(adapter, cgm_6m_spec(args[1], args[2]), builder_path = builder)
} else {
  stop("Supply a cohort RDS or the two source archives, followed by an output CSV.")
}
trial <- subset(cohort$trial, model_complete & hba1c0 < 10 & age >= 8 & duration >= 1)
registry <- subset(cohort$registry_indexed, complete_X)
features <- c("hba1c0", "age", "duration", "male", "pump")
trial_rows <- cbind(as.matrix(trial[features]), Y = trial$Y)
arms <- list(trial_rows[trial$A == 1L, ], trial_rows[trial$A == 0L, ])
counts <- vapply(arms, nrow, 1L)
n <- sum(counts)
r <- counts[1] / n
z <- cbind(1, as.matrix(registry[features]))
measured <- as.logical(registry$observed_Y)
zobs <- z[measured, , drop = FALSE]

fit <- function(trial_weights, registry_weights, scores = FALSE) {
  response <- glm.fit(z, as.numeric(measured), weights = registry_weights, family = quasibinomial())
  pi <- response$fitted.values
  outcome_weights <- registry_weights[measured] / pi[measured]
  outcome <- lm.wfit(zobs, registry$Y[measured], outcome_weights)
  gamma <- outcome$coefficients
  beta <- gamma[-1]
  means <- Map(function(x,w) drop(crossprod(x,w))/sum(w),arms,trial_weights)
  centered <- Map(function(x,m) sweep(x,2,m),arms,means)
  covs <- Map(function(x,w,k) crossprod(x, x*w)/(sum(w)*k),centered,trial_weights,counts)
  k <- length(features)
  h <- seq_len(k)
  iy <- k+1L
  q <- means[[1]][h] - means[[2]][h]
  pooled <- r*means[[1]][h]+(1-r)*means[[2]][h]
  v <- covs[[1]] + covs[[2]]
  A <- v[h,h]
  K <- r*covs[[1]][h,h]-(1-r)*covs[[2]][h,h]
  ell_s <- solve(A,v[h,iy])
  ell_d <- solve(A,drop(K %*% beta)+covs[[2]][h,iy])
  effects <- c(trial = means[[1]][iy]-means[[2]][iy]-sum(q*ell_s),
               adjusted_gap = sum(c(1,pooled)*gamma)-means[[2]][iy]-sum(q*ell_d))
  names(effects) <- c("Retained-arm effect","Adjusted external discrepancy")
  if (!scores) return(effects)

  qa <- drop(solve(A,q))
  pieces <- lapply(seq_along(arms), function(j) {
    x <- centered[[j]][,h,drop=FALSE]
    y <- centered[[j]][,iy]
    sign <- c(1,-1)[j]
    allocation <- c(r,1-r)[j]
    frozen <- cbind(sign*(y-drop(x %*% ell_s)),
                    allocation*drop(x %*% beta)-(j==2)*y-sign*drop(x %*% ell_d))
    slope <- cbind(y-drop(x %*% ell_s),
                   sign*allocation*drop(x %*% beta)+(j==2)*y-drop(x %*% ell_d))
    correction <- slope * drop(x %*% qa)
    correction <- sweep(correction,2,colMeans(correction))/counts[j]
    list(frozen=frozen/counts[j], full=(frozen-correction)/counts[j])
  })
  gram <- crossprod(zobs,zobs*outcome_weights)
  logit_info <- crossprod(z,z*(pi*(1-pi)))
  cross <- crossprod(zobs,zobs*(outcome_weights*outcome$residuals*(1-pi[measured])))
  registry_scores <- matrix(0,nrow(z),ncol(z))
  registry_scores[measured,] <- zobs*(outcome_weights*outcome$residuals)
  registry_scores <- registry_scores - (z*(measured-pi)) %*% solve(logit_info,t(cross))
  reg_if <- registry_scores %*% solve(gram)
  delta_gamma <- c(1, pooled-drop(crossprod(K,qa)))
  frozen <- rbind(pieces[[1]]$frozen,pieces[[2]]$frozen,cbind(0, reg_if %*% c(1,pooled)))
  full <- rbind(pieces[[1]]$full,pieces[[2]]$full,cbind(0, reg_if %*% delta_gamma))
  list(estimates=effects, frozen=frozen, full=full)
}

base <- fit(lapply(counts, function(k) rep(1,k)), rep(1,nrow(z)), TRUE)
# Independently refit the response regression, weighted projection and both slopes.
n_all <- n+nrow(z)
times <- seq_len(n_all)
for (j in seq_len(8)) {
  direction <- sin(times*j/29)+cos(times/(j+3))
  refit <- function(step) {
    weights <- exp(step*direction)
    fit(list(weights[seq_len(counts[1])],weights[counts[1]+seq_len(counts[2])]),
        weights[n+seq_len(nrow(z))])
  }
  eps <- 0.00002
  numerical <- (refit(eps)-refit(-eps))/(2*eps)
  analytic <- drop(crossprod(base$full,direction))
  stopifnot(max(abs(numerical-analytic)) < 1e-7)
}
se <- sqrt(colSums(base$full^2))
result <- data.frame(target=names(base$estimates), estimate=unname(base$estimates),
                     slope_fixed_se=sqrt(colSums(base$frozen^2)), slope_fitted_se=se,
                     lower=unname(base$estimates)-qnorm(.975)*se,
                     upper=unname(base$estimates)+qnorm(.975)*se)
write.csv(result, tail(args,1),row.names=FALSE)
print(result, row.names=FALSE)
