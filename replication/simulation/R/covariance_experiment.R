# Paired covariance experiment. Both interval variants use the same simulated patients.
run_covariance_experiment <- function(here, args, unbiased = FALSE) {
  folder <- if (length(args)) args[1] else file.path("results", "gaussian")
  reps <- if (length(args)>=2) as.integer(args[2]) else 20000L
  stopifnot(reps>=2L)
  dir.create(folder, showWarnings=FALSE, recursive=TRUE)
  set.seed(20261126)
  sizes <- c(25,25,50)
  groups <- lapply(sizes, function(n) {
    y <- matrix(rnorm(n*reps,sd=.5),nrow=reps)
    mean <- rowMeans(y)
    v <- rowMeans((y-mean)^2)/n
    list(mu=mean,original=v,unbiased=v*n/(n-1))
  })
  means <- lapply(groups,"[[","mu")
  vs <- list(as.list(.25/sizes),lapply(groups,"[[","original"))
  if (unbiased) vs[[3]] <- lapply(groups,"[[","unbiased")
  geometry <- function(v) {
    s <- sqrt(v[[2]]+v[[3]])
    w <- v[[2]]/s^2
    sigma <- sqrt(v[[1]]+v[[2]]*v[[3]]/s^2)
    list(s=s,w=w,sigma=sigma,r=w*s/sigma)
  }
  geoms <- lapply(vs, geometry)
  keys <- lapply(geoms,function(g) data.frame(method="design_REML_95",
                    critical_r_upper=ceiling(g$r/.025)*.025,
                    critical_b_upper=ceiling((.5/g$s)/.25)*.25))
  bins <- unique(do.call(rbind,keys))
  cache <- file.path(folder,"covariance_critical_values.csv")
  existing <- if (file.exists(cache)) read.csv(cache) else NULL
  missing <- if (is.null(existing)) bins else bins[!calibration_key(bins) %in% calibration_key(existing),]
  groups <- split(missing,missing$critical_r_upper)
  calculated <- do.call(rbind,lapply(groups,function(g)
    calibrate_rule("design_REML_95",g$critical_r_upper[1],g$critical_b_upper)))
  lookup <- rbind(existing,calculated)
  if (nrow(missing)) write.csv(lookup,cache,row.names=FALSE)
  critical <- lapply(keys,function(key) lookup$critical_value[match(calibration_key(key),calibration_key(lookup))])
  known <- geoms[[1]]
  bound <- .5/known$s
  probability <- function(t) gaussian_coverage("design_REML_95",known$r,bound,t,40)(critical[[1]])
  t <- seq(0,bound,length.out=501)
  j <- which.min(probability(t))
  stopifnot(j>1,j<length(t))
  interior <- optimize(probability,t[c(j-1,j+1)],tol=1e-10)
  gaps <- c(Interior=interior$minimum*known$s,Boundary=.5)
  covers <- function(i,gap) {
    v <- vs[[i]]
    g <- geoms[[i]]
    delta <- means[[3]] + gap - means[[2]]
    trial <- means[[1]]-means[[2]]
    d <- delta/g$s
    psi <- d
    outside <- abs(d)>qnorm(.975)
    psi[outside] <- 1/d[outside]
    a <- v[[2]]/(v[[2]]+v[[3]]+.5^2)
    se <- sqrt(v[[1]]+(1-a)^2*v[[2]]+a^2*v[[3]])
    estimate <- cbind(trial,trial-g$w*delta,trial-a*delta,trial-g$w*g$s*psi)
    h <- list(qnorm(.975)*sqrt(v[[1]]+v[[2]]),qnorm(.975)*g$sigma,
              se*folded_critical(.5*a/se),g$sigma*critical[[i]])
    sapply(seq_along(h),function(j) as.numeric(abs(estimate[,j])<=h[[j]]))
  }
  methods <- c("Trial only","Full GLS","Fixed-$B$ GLS","Thresholded REML")
  mcse <- function(x) sd(x)/sqrt(reps)
  # Use half-up rounding for table entries that are exact hundredth-percent ties.
  pct <- function(x,signed=FALSE) {
    num <- as.integer(round(2*sum(x)))
    value <- sign(num)*floor((abs(num)*10000+reps)/(2*reps))/100
    sprintf(if (signed) "%+.2f" else "%.2f",value)
  }
  results <- list()
  tab <- character()
  for (setting in names(gaps)) {
    gap <- unname(gaps[setting])
    signs <- lapply(c(-1,1),function(sign) lapply(seq_along(vs),covers,gap=sign*gap))
    average <- Map(function(x,y) (x+y)/2,signs[[1]],signs[[2]])
    labels <- list(negative=signs[[1]],positive=signs[[2]],"sign average"=average)
    for (j in seq_along(methods)) {
      for (label in names(labels)) {
        flags <- labels[[label]]
        k <- flags[[1]][,j]
        o <- flags[[2]][,j]
        row <- data.frame(setting=setting,sign=label,method=methods[j],replications=reps,absolute_gap=gap)
        if (!unbiased) {
          row <- cbind(row,standardized_abs_gap=gap/known$s,oracle_r=known$r,
                       oracle_critical_threshold_reml=critical[[1]],integral_threshold_reml=probability(gap/known$s),
                       coverage_oracle=mean(k),coverage_feasible=mean(o),mcse_oracle=mcse(k),mcse_feasible=mcse(o),
                       paired_difference=mean(o-k),paired_mcse=mcse(o-k))
          if (label=="sign average") tab <- c(tab,paste(c(if (j==1) setting else "",methods[j],pct(k),
                                    pct(o),pct(o-k,TRUE),sprintf("%.2f",100*mcse(o-k))),collapse=" & "))
        } else {
          u <- flags[[3]][,j]
          row <- cbind(row,coverage_known=mean(k),coverage_ss_n2=mean(o),coverage_unbiased=mean(u),
                       mcse_known=mcse(k),mcse_ss_n2=mcse(o),mcse_unbiased=mcse(u),
                       unbiased_minus_ss_n2=mean(u-o),mcse_unbiased_minus_ss_n2=mcse(u-o),
                       unbiased_minus_known=mean(u-k),mcse_unbiased_minus_known=mcse(u-k))
          if (label=="sign average") tab <- c(tab,paste(c(if (j==1) format(round(gap,5)) else "",methods[j],
                   pct(k),pct(o),pct(u),sprintf("%s (%.2f)",pct(u-o,TRUE),100*mcse(u-o)),
                   sprintf("%s (%.2f)",pct(u-k,TRUE),100*mcse(u-k))),collapse=" & "))
        }
        results[[length(results)+1]] <- row
      }
    }
  }
  out <- do.call(rbind,results)
  if (unbiased) {
    refpath <- file.path(folder,"covariance_stress.csv")
    if (file.exists(refpath)) {
      ref <- read.csv(refpath)
      stopifnot(identical(out[c("setting","sign","method","replications")],ref[c("setting","sign","method","replications")]),
                max(abs(out$coverage_known-ref$coverage_oracle),abs(out$coverage_ss_n2-ref$coverage_feasible))<1e-12)
    }
    tex <- c("\\begin{tabular}{@{}llrrrrr@{}}\\toprule",
             " & & & \\multicolumn{2}{c}{Estimated} & \\multicolumn{2}{c}{Corrected minus}\\\\",
             "\\cmidrule(lr){4-5}\\cmidrule(l){6-7}",
             "Gap & Interval & Known & Original & Corrected & Original (SE) & Known (SE)\\\\\\midrule",
             paste0(tab[1:4],"\\\\"),"\\midrule",paste0(tab[5:8],"\\\\"))
  } else {
    tex <- c("\\begin{tabular}{@{}llrrrr@{}}\\toprule",
             "Gap magnitude & Interval & Oracle & Feasible & Difference & MCSE\\\\\\midrule",paste0(tab,"\\\\"))
  }
  write.csv(out,file.path(folder,if (unbiased) "covariance_unbiased.csv" else "covariance_stress.csv"),row.names=FALSE)
  writeLines(c(tex,"\\bottomrule\\end{tabular}"),file.path(folder,if (unbiased) "covariance_unbiased_table.tex" else "covariance_table.tex"))
  invisible(out)
}
