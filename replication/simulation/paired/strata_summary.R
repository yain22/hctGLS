# Summarize the paired simulation output. Pass the results directory as an optional argument.
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
here <- dirname(normalizePath(script))
out <- if (length(args)) args[1] else file.path(here, "strata_results")
con <- gzfile(file.path(out, "strata_draws.csv.gz"), "rt")
d <- read.csv(con)
close(con)
d$error <- d$estimate - .25
d$covered <- 100 * (abs(d$error) <= d$halfwidth)
d$width <- 2*d$halfwidth
d$selected <- d$select_minus + d$select_middle + d$select_plus
stopifnot(!anyDuplicated(d[c("setting","method","replicate")]), all(d$selected <= d$n_minus + d$n_middle + d$n_plus))
metrics <- function(a) {
  rmse <- sqrt(mean(a$error^2))
  c(bias = mean(a$error), rmse = rmse, coverage = mean(a$covered), width = mean(a$width))
}
influence <- function(a) {
  rmse <- sqrt(mean(a$error^2))
  cbind(bias = a$error, rmse = a$error^2/(2*rmse), coverage = a$covered, width = a$width)
}
mcse <- function(contributions) {
  apply(contributions, 2L, sd)/sqrt(nrow(contributions))
}
summary <- list()
paired <- list()
selection <- list()
for (setting in unique(d$setting)) {
  data <- d[d$setting == setting, ]
  ref <- subset(data, method == "acw.lasso")
  ref <- ref[order(ref$replicate), ]
  for (method in unique(data$method)) {
    z <- data[data$method == method, ]
    z <- z[order(z$replicate), ]
    keep <- is.finite(z$error) & is.finite(z$halfwidth)
    if (method != "acw.final") stopifnot(all(keep))
    v <- metrics(z[keep, ])
    se <- mcse(influence(z[keep, ]))
    names(se) <- paste0(names(se), "_mcse")
    summary[[length(summary) + 1L]] <- data.frame(setting, method, complete = sum(keep),
                                                    as.list(c(v, se)))
    if (method == "fixed_GLS") {
      stopifnot(identical(z$replicate, ref$replicate))
      gain <- metrics(z) - metrics(ref)
      p <- mcse(influence(z) - influence(ref))
      names(p) <- paste0(names(p), "_mcse")
      paired[[setting]] <- data.frame(setting, as.list(c(gain, p)))
    }
  }
  rates <- function(s, n) c(rate = 100*sum(s)/sum(n),
                              mcse = 100*sd(s - sum(s)/sum(n)*n)/(sqrt(length(s))*mean(n)))
  selection[[setting]] <- data.frame(setting, stratum = c("low","middle","high","all"),
               rbind(rates(ref$select_minus,ref$n_minus), rates(ref$select_middle,ref$n_middle),
                     rates(ref$select_plus,ref$n_plus), rates(ref$selected,ref$n_minus+ref$n_middle+ref$n_plus)),
               minimum_selected = min(ref$selected), maximum_selected = max(ref$selected),
               none_selected = sum(ref$selected == 0L), exceeding_matching_cap = sum(ref$selected > 150L))
}
write.csv(do.call(rbind, summary), file.path(out, "strata_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, paired), file.path(out, "strata_paired.csv"), row.names = FALSE)
write.csv(do.call(rbind, selection), file.path(out, "strata_selection.csv"), row.names = FALSE)
