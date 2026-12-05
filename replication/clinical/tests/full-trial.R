# Synthetic cohorts exercise the two complete-case treatment-effect targets.
set.seed(159)
profile <- function(n) {
    data.frame(hba1c0=rnorm(n,8,.7),age=runif(n,7,35),duration=runif(n,.5,14),
               male=rbinom(n,1,.5),pump=rbinom(n,1,.45))
}
trial <- profile(240)
trial$A <- sample(rep(0:1,each=120))
trial$model_complete <- TRUE
trial$Y <- with(trial,.2*A + .3*hba1c0 - .03*age + rnorm(nrow(trial)))
external <- profile(350)
external$complete_X <- TRUE
external$observed_Y <- rbinom(nrow(external),1,.75)==1
external$Y <- with(external,.3*hba1c0 - .03*age + rnorm(nrow(external)))
external$Y[!external$observed_Y] <- NA_real_

test_analysis <- function(trial, external) {
    cache <- tempfile(fileext=".rds")
    output <- tempfile(fileext=".csv")
    on.exit(unlink(c(cache,output)))
    saveRDS(list(trial=trial,registry_indexed=external),cache)
    script <- file.path("replication","clinical","full_trial.R")
    status <- system2(file.path(R.home("bin"),"Rscript"),
                      c("--vanilla",shQuote(script),shQuote(cache),shQuote(output)))
    stopifnot(status==0L)
    d <- read.csv(output)
    sub <- with(trial,age>=8 & duration>=1 & hba1c0<10)
    stopifnot(nrow(d)==8L,identical(unique(d$B),c(Inf,0,.25,.50)),
              all(d$borrowing_n==sum(sub)),all(d$registry_responders==sum(external$observed_Y)),
              all(d$trial_n[d$target=="Complete trial"]==nrow(trial)),
              all(d$trial_n[d$target=="Shared eligibility"]==sum(sub)))
    base <- d[is.infinite(d$B),]
    baseline <- base$estimate[match(d$target,base$target)]
    coefficient <- -d$covariance/(d$gap_se^2 + d$B^2)
    stopifnot(max(abs(d$estimate-baseline-coefficient*d$gap))<1e-12)
    finite <- is.finite(d$B)
    shift <- numeric(nrow(d))
    shift[finite] <- abs(coefficient[finite])*d$B[finite]/d$sampling_se[finite]
    interval_se <- ifelse(finite, d$sampling_se, d$rct_jackknife_se)
    critical <- (d$upper-d$lower)/(2*interval_se)
    stopifnot(max(abs(pnorm(critical-shift)-pnorm(-critical-shift)-.95))<1e-10)
    source(file.path("R","rct_jackknife.R"),local=TRUE)
    for (i in seq_len(nrow(base))) {
        rows <- if (base$target[i] == "Complete trial") seq_len(nrow(trial)) else which(sub)
        x <- as.matrix(trial[rows, c("hba1c0","age","duration","male","pump")])
        ref <- rct_gls_jackknife(trial$Y[rows], trial$A[rows], x)
        stopifnot(abs(ref["se"] - base$rct_jackknife_se[i]) < 1e-10,
                  abs(ref["joint_variance"] - base$sampling_se[i]^2) < 1e-10)
    }

    # Nonrespondents contribute only to response weighting. A unit-weight refit
    # should be identical when these registry rows are removed.
    unit_fit <- function(registry) {
        saveRDS(list(trial=trial,registry_indexed=registry),cache)
        args <- c("--vanilla",script,"--unit-weights",cache,output)
        stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(args))==0L)
        read.csv(output)
    }
    unit <- unit_fit(external)
    responders <- unit_fit(external[external$observed_Y, ])
    stopifnot(nrow(unit)==2L,all(unit$B==0),
              isTRUE(all.equal(unit,responders,tolerance=1e-12)))
    d
}
mixed <- test_analysis(trial,external)
stopifnot(any(mixed$trial_n!=mixed$borrowing_n))
trial$age <- trial$age+2
trial$duration <- trial$duration+1
trial$hba1c0 <- pmin(9.9,trial$hba1c0)
all_eligible <- test_analysis(trial,external)
a <- subset(all_eligible,target=="Complete trial")
b <- subset(all_eligible,target=="Shared eligibility")
stopifnot(isTRUE(all.equal(a$estimate,b$estimate,tolerance=1e-12)),
          isTRUE(all.equal(a$sampling_se,b$sampling_se,tolerance=1e-12)))
