script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))

source(file.path(here, "R/gaussian_calibration.R"))
# Integrate over X1 and the normal residual. X2,...,X10 are centered,
# independent of selection, and included in all regressions with their true slopes.
gx <- gauss_rule(160)
ge <- gauss_rule(100,"normal")
X <- rep(gx$x, times=length(ge$x))
E <- rep(ge$x, each=length(gx$x))
W <- as.vector(outer(gx$w/2,ge$w))
scenarios <- c("S0_covariates","S1_external_selection","S2_projection","S3_trial_selection","S4_shared_selection")
population <- function(scenario,degree) {
  y <- 1+1.5*X + if (scenario==scenarios[3]) 2*(X^2-1/3)+E else E
  pr <- .4+.2*X
  pe <- .4-.2*X
  if (scenario==scenarios[2]) pe <- plogis(-.3-.8*X+E)
  if (scenario==scenarios[3]) pr <- .1+.8*X^2
  if (scenario==scenarios[4]) pr <- plogis(-.3+.4*X+.8*E)
  if (scenario==scenarios[5]) {
    pr <- pr*plogis(E)
    pe <- pe*plogis(E)
  }
  wr <- W*pr/sum(W*pr)
  we <- W*pe/sum(W*pe)
  z <- cbind(1,X)
  if (degree==2) z <- cbind(z,X^2)
  coeff <- function(w) solve(crossprod(z,w*z),crossprod(z,w*y))
  gu <- coeff(W)
  ge <- coeff(we)
  zt <- colSums(z*wr)
  mu <- sum(y*wr)
  eta <- sum(zt*gu)
  raw <- sum(zt*ge)
  full_basis <- function(b) c(b[1:2],rep(c(.20,-.20),length.out=9L),b[-(1:2)])
  data.frame(scenario=scenario,degree=degree,mu0=mu,trial_mean_x=zt[2],trial_mean_x2=sum(wr*X^2),
             trial_selection_rate=sum(W*pr), external_selection_rate=sum(W*pe), external_raw_mean=sum(we*y),
             eta_weighted=eta,delta_weighted=eta-mu,eta_unweighted=raw,delta_unweighted=raw-mu,
             gamma_u=paste(sprintf("%.16g",full_basis(gu)),collapse=";"),
             gamma_raw=paste(sprintf("%.16g",full_basis(ge)),collapse=";"))
}
out <- do.call(rbind,Map(population,scenarios[c(1,2,3,3,4,5)],c(1,1,1,2,1,1)))
stopifnot(all(abs(out$delta_weighted)<.5),abs(out$mu0[1]-1.25)<1e-10,
          abs(out$delta_weighted[3]+.3878787878787879)<1e-10)
args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args)) args[1] else "results"
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
write.csv(out,file.path(outdir,"population_truth.csv"),row.names=FALSE)
