# Additional paired comparison of fixed and trial-only GLS, using IDs 1--50000.
# The first 1000 are the Table S4 trials. Run with Rscript strata_50000.R [workers] [output.csv].
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1L]) else 1L
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
here <- dirname(normalizePath(script))
fits <- file.path(here, "..", "R")
folder <- file.path(here, "..", "results")
out <- if (length(args)>1L) args[2L] else file.path(folder, "strata_50000.csv")
stopifnot(is.finite(workers),workers>=1L)
load_methods <- function() {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  source(file.path(here,"strata_samples.R"))
  source(file.path(fits,"gls_methods.R"))
  invisible(NULL)
}
run_one <- function(i) {
  drawings <- strata_samples(i)
  # The four configurations use a common external sample with unit weights.
  ext <- regression_summary(drawings$external, degree=2L, design=TRUE)
  vapply(drawings$trials, function(tr) {
    h <- as.matrix(tr[study_basis(tr,degree=2L)])
    m <- moment_stack_from_summary(tr$Y,tr$A,h,ext$gamma,ext$Vgamma)
    f <- gls_estimate(m,B=.25)
    t <- gls_estimate(m,trial_only=TRUE)
    c(unname(f[c("estimate","se","halfwidth")]),unname(t[c("estimate","se","halfwidth")]))
  }, numeric(6))
}
run <- function(ids) {
  if (workers==1L) {
    load_methods()
    return(lapply(ids,run_one))
  }
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl,c("here","fits","load_methods","run_one"))
  parallel::clusterCall(cl,load_methods)
  parallel::parLapply(cl,ids,run_one)
}
draws <- run(seq_len(50000L))
settings <- colnames(draws[[1L]])
x <- t(do.call(cbind,draws))
stopifnot(nrow(x)==200000L,all(is.finite(x)),all(x[,c(2,3,5,6)]>0))
summarise <- function(j) {
  z <- x[seq(j,nrow(x),by=4),]
  n <- nrow(z)
  fixed <- abs(z[,1]-.25)<=z[,3]
  trial <- abs(z[,4]-.25)<=z[,6]
  ordinary <- abs(z[,1]-.25)<=qnorm(.975)*z[,2]
  # Keep both estimators on the same replicate when calculating the MCSE.
  gain <- fixed-trial
  data.frame(setting=settings[j],delta_P=c(0,.10,0,.30)[j],B=.25,n=n,
    fixed=100*mean(fixed),trial=100*mean(trial),
    fixed_mcse=100*sd(fixed)/sqrt(n),trial_mcse=100*sd(trial)/sqrt(n),
    gain=100*mean(gain),gain_mcse=100*sd(gain)/sqrt(n),
    fixed_se_sd=mean(z[,2])/sd(z[,1]),trial_se_sd=mean(z[,5])/sd(z[,4]),
    fixed_width=2*mean(z[,3]),trial_width=2*mean(z[,6]),
    fixed_bias=mean(z[,1])-.25,trial_bias=mean(z[,4])-.25,
    ordinary=100*mean(ordinary),calibration_gain=100*mean(fixed-ordinary),
    calibration_mcse=100*sd(fixed-ordinary)/sqrt(n),
    original_fixed=100*mean(fixed[1:1000]),original_trial=100*mean(trial[1:1000]))
}
results <- do.call(rbind,lapply(seq_along(settings),summarise))
stopifnot(identical(settings,c("agreement","one_stratum","cancellation","beyond_allowance")))
print(results,digits=6)
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
write.csv(results,out,row.names=FALSE)
