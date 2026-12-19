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
upper <- cohort$spec$hba1c_upper
if (is.null(upper)) upper <- 10
trial <- subset(cohort$trial, model_complete & hba1c0 < upper & age >= 8 & duration >= 1)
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
clinical_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(clinical_dir, "retained_arm_fit.R"))
# Check the complete-record target by independently tilting the observed empirical
# measures, refitting both registry stages and the full and below-cutoff trial fits.
trial <- subset(cohort$trial, model_complete)
x <- as.matrix(trial[features])
eligible <- with(trial, hba1c0 < upper & age >= 8 & duration >= 1)
response <- glm.fit(z, as.numeric(measured), family = binomial())$fitted.values
outcome <- lm.wfit(zobs, registry$Y[measured], 1 / response[measured])
gamma <- outcome$coefficients
beta <- gamma[-1L]
gram <- crossprod(zobs, zobs / response[measured])
info <- crossprod(z, z * (response * (1 - response)))
cross <- crossprod(zobs, zobs * (outcome$residuals * (1 - response[measured]) / response[measured]))
score <- matrix(0, nrow(z), ncol(z))
score[measured, ] <- zobs * (outcome$residuals / response[measured])
score <- score - (z * (measured - response)) %*% solve(info, t(cross))
coefficient_if <- score %*% solve(gram)
all_fit <- retained_arm_fit(trial, x, gamma, rep(TRUE,nrow(trial)))
eligible_fit <- retained_arm_fit(trial, x, gamma, eligible)
first_order <- rbind(cbind(all_fit$effect_if,eligible_fit$gap_if),
                     cbind(0,drop(coefficient_if %*% eligible_fit$gamma_gradient)))
trial_n <- nrow(trial)
direct_refit <- function(direction, eps) {
  trial_weights <- exp(eps * direction[seq_len(trial_n)])
  # Fix full retained-arm sizes; their eligible counts and relative shares vary.
  trial_weights <- trial_weights / ave(trial_weights, trial$A)
  registry_weights <- exp(eps * direction[trial_n+seq_len(nrow(z))])
  pi <- glm.fit(z,as.numeric(measured),weights=registry_weights,family=quasibinomial())$fitted.values
  gamma <- lm.wfit(zobs,registry$Y[measured],registry_weights[measured]/pi[measured])$coefficients
  parameters <- function(included) {
    rows <- lapply(c(1L,0L),function(a) which(trial$A==a & included))
    sizes <- vapply(rows,function(i) sum(trial_weights[i]),0)
    fraction <- sizes/sum(sizes)
    combination <- cbind(x,Y=trial$Y)
    means <- lapply(rows,function(i) colSums(combination[i,]*trial_weights[i])/sum(trial_weights[i]))
    cov <- lapply(seq_along(rows),function(g) {
      i <- rows[[g]]
      u <- sweep(combination[i,],2,means[[g]])
      crossprod(u,u*trial_weights[i])/sizes[g]^2
    })
    k <- seq_len(ncol(x))
    iy <- ncol(combination)
    V <- cov[[1]] + cov[[2]]
    J <- means[[1]][k] - means[[2]][k]
    trial_slope <- solve(V[k,k],V[k,iy])
    K <- fraction[1]*cov[[1]][k,k]-fraction[2]*cov[[2]][k,k]
    gap_slope <- solve(V[k,k],K %*% gamma[-1L]+cov[[2]][k,iy])
    pooled <- fraction[1]*means[[1]][k]+fraction[2]*means[[2]][k]
    c(effect=unname(means[[1]][iy]-means[[2]][iy]-sum(J*trial_slope)),
      gap=unname(sum(c(1,pooled)*gamma)-means[[2]][iy]-sum(J*gap_slope)))
  }
  c(parameters(rep(TRUE,trial_n))[1],parameters(eligible)[2])
}
steps <- seq_len(nrow(first_order))
largest_error <- 0
for (j in seq_len(8)) {
  direction <- sin(steps*j/29)+cos(steps/(j+3))
  if (j==6L) direction <- c(as.numeric(!eligible), numeric(nrow(z)))
  if (j==7L) direction[seq_len(trial_n)] <- 0
  if (j==8L) direction[trial_n+seq_len(nrow(z))] <- 0
  eps <- 0.00002
  numeric_gradient <- (direct_refit(direction,eps)-direct_refit(direction,-eps))/(2*eps)
  largest_error <- max(largest_error,abs(numeric_gradient-crossprod(first_order,direction)))
}
stopifnot(largest_error < 1e-7)
joint <- crossprod(first_order)
new_est <- c(all_fit$estimate,eligible_fit$gap)
new_se <- sqrt(diag(joint))
# Hold the fitted slopes fixed only for the original diagnostic columns.
frozen_trial <- function(kept) {
  groups <- lapply(c(1L,0L),function(a) which(kept & trial$A==a))
  ns <- lengths(groups)
  r <- ns[1]/sum(ns)
  mu <- lapply(groups,function(i) colMeans(x[i,,drop=FALSE]))
  xx <- Map(function(i,m) sweep(x[i,,drop=FALSE],2,m),groups,mu)
  yy <- lapply(groups,function(i) trial$Y[i]-mean(trial$Y[i]))
  V <- Map(function(z,k) crossprod(z)/k^2,xx,ns)
  C <- Map(function(z,y,k) drop(crossprod(z,y))/k^2,xx,yy,ns)
  A <- V[[1]]+V[[2]]
  ls <- solve(A,C[[1]]+C[[2]])
  ld <- solve(A,(r*V[[1]]-(1-r)*V[[2]])%*% beta+C[[2]])
  pieces <- matrix(0,nrow(trial),2)
  for(g in seq_along(groups)){
    sign <- c(1,-1)[g]
    pieces[groups[[g]],] <- cbind(sign*(yy[[g]]-xx[[g]]%*%ls),
      (ns[g]/sum(ns))*xx[[g]]%*% beta-(g==2L)*yy[[g]]-sign*xx[[g]]%*%ld)/ns[g]
  }
  pieces[,2] <- pieces[,2] + sum((mu[[1]]-mu[[2]])*beta)*
    (trial$A-r)*(kept-ave(as.numeric(kept),trial$A))/sum(ns)
  list(trial=pieces,reg=as.vector(coefficient_if%*%c(1,r*mu[[1]]+(1-r)*mu[[2]])))
}
f1 <- frozen_trial(rep(TRUE,trial_n))
f2 <- frozen_trial(eligible)
extended <- data.frame(target=c("Complete-trial retained-arm effect","Below-cutoff gap for complete trial"),
                       estimate=new_est,
                       slope_fixed_se=sqrt(c(sum(f1$trial[,1]^2),sum(f2$trial[,2]^2)+sum(f2$reg^2))),
                       slope_fitted_se=new_se,lower=new_est-qnorm(.975)*new_se,
                       upper=new_est+qnorm(.975)*new_se)
result$covariance_with_gap <- crossprod(base$full)[,2]
extended$covariance_with_gap <- joint[,2]
result <- rbind(result,extended)
message(sprintf("Complete-trial directional derivative check: maximum absolute difference %.3g.",largest_error))
write.csv(result, tail(args,1),row.names=FALSE)
print(result, row.names=FALSE)
