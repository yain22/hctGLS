# Refit the GLS methods on the same seeded trials used for the lasso intervals.
# Rscript tap_intervals.R [output CSV.gz]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
here <- dirname(normalizePath(script))
simulation <- dirname(here)
source(file.path(here, "strata_samples.R"))
source(file.path(simulation, "R", "gls_methods.R"))
archive <- file.path(simulation, "reference", "paired_intervals.csv.gz")
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else file.path(here, "strata_results", "paired_intervals.csv.gz")
old <- read.csv(archive)
keys <- c("replicate", "setting")
lasso <- old[c(keys, "lasso_estimate", "lasso_halfwidth", "rct_only_se")]
stopifnot(!anyDuplicated(lasso[keys]))
rows <- lapply(sort(unique(lasso$replicate)), function(j) {
  draws <- strata_samples(j)
  do.call(rbind, lapply(names(draws$trials), function(setting) {
    m <- moment_stack(draws$trials[[setting]], draws$external, degree = 2L)
    bounded <- gls_estimate(m, B = .25)
    full <- gls_estimate(m)
    trial <- gls_estimate(m, trial_only = TRUE)
    data.frame(replicate = j, setting = setting, gls_estimate = unname(bounded["estimate"]),
               gls_halfwidth = unname(bounded["halfwidth"]), gls_se = unname(bounded["se"]),
               gap_z = adjusted_control_gap(m)[["z"]],
               full = unname(full["estimate"]), full_se = unname(full["se"]),
               trial = unname(trial["estimate"]), trial_se = unname(trial["se"]))
  }))
})
fresh <- do.call(rbind,rows)
# The saved lasso values may be combined with these fits only if both GLS
# anchors agree on every trial. Matching replicate numbers alone is insufficient.
anchors <- c("full","full_se","trial","trial_se","gls_estimate","gls_halfwidth","gls_se")
check <- merge(fresh,old[c(keys,anchors)],by=keys,all=TRUE)
stopifnot(nrow(check)==nrow(lasso),!anyDuplicated(check[keys]))
for (name in anchors)
  stopifnot(max(abs(check[[paste0(name,".x")]]-check[[paste0(name,".y")]])) < 1e-10)
fits <- merge(fresh, lasso, by = keys)
stopifnot(nrow(fits) == nrow(lasso), all(is.finite(as.matrix(fits[-2L]))))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
con <- gzfile(out, "wt")
tryCatch(write.csv(fits, con, row.names = FALSE), finally = close(con))
