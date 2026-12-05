# Refit the first 1,000 simulated trials, then validate on 5,000 new trials per setting.
# Rscript validate_rct_jackknife.R [simulation directory] [output directory] [workers]
args <- commandArgs(TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
here <- dirname(normalizePath(script))
simulation <- if (length(args)) normalizePath(args[1L]) else here
out <- if (length(args) >= 2L) args[2L] else file.path(simulation,"results","rct_jackknife")
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
stopifnot(workers >= 1L, workers <= 10L)
paths <- c(file.path(here,"rct_jackknife.R"), file.path(simulation,"..","..","R","rct_jackknife.R"),
           file.path(simulation,"..","..","rct_jackknife.R"))
helper <- paths[file.exists(paths)][1L]
if (is.na(helper)) stop("The RCT-only jackknife source could not be located.")
generator <- file.path(simulation, "R", "gls_methods.R")
if (!file.exists(generator)) generator <- file.path(simulation,"simulation_implementation","fits","gls_methods.R")
source(generator)
source(helper)
settings <- c("S0_covariates", "S1_external_selection", "S2_projection",
              "S3_trial_selection", "S4_shared_selection")
task <- function(job) {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    s <- job$scenario
    scenario <- settings[s]
    degrees <- if (s == 3L) 1:2 else 1L
    rows <- lapply(job$ids, function(id) {
        set.seed(20261119L + s*100000L + job$offset + id)
        trial <- sample_source(300L, scenario, "trial")
        a <- sample(rep(0:1, c(100L, 200L)))
        fits <- t(vapply(degrees, function(degree) {
            x <- as.matrix(trial[study_basis(trial, degree)])
            unname(rct_gls_jackknife(trial$Y, a, x)[c("estimate", "halfwidth", "joint_variance")])
        }, numeric(3L)))
        cbind(rep = id, degree = degrees, fits)
    })
    values <- as.data.frame(do.call(rbind, rows))
    names(values) <- c("rep","degree","estimate","halfwidth","rct_joint_variance")
    data.frame(scenario = substr(scenario,1L,2L), values[c("degree","rep","estimate","halfwidth","rct_joint_variance")],
               old_halfwidth = qnorm(.975)*sqrt(values$rct_joint_variance))
}
summarize <- function(x, sample) {
    do.call(rbind, lapply(split(x, list(x$scenario,x$degree), drop=TRUE), function(d) {
        n <- nrow(d)
        covered <- abs(d$estimate) <= d$halfwidth
        old <- abs(d$estimate) <= d$old_halfwidth
        rate <- mean(covered)
        data.frame(sample = sample, scenario=d$scenario[1L], degree=d$degree[1L], n=n,
            bias=mean(d$estimate), rmse=sqrt(mean(d$estimate^2)), coverage_percent=100*rate,
            coverage_mcse_pp=100*sqrt(rate*(1-rate)/n), mean_width=2*mean(d$halfwidth),
            old_coverage_percent=100*mean(old), old_mean_width=2*mean(d$old_halfwidth),
            paired_change_mcse_pp=100*sd(as.integer(covered)-as.integer(old))/sqrt(n))
    }))
}
run <- function() {
    dir.create(out, showWarnings=FALSE, recursive=TRUE)
    if (workers > 1L) {
        pool <- parallel::makeCluster(workers)
        on.exit(parallel::stopCluster(pool))
        parallel::clusterExport(pool, c("generator","helper","settings","task"))
        parallel::clusterEvalQ(pool, {source(generator); source(helper); NULL})
    }
    summaries <- list()
    for (phase in c("original","validation")) {
        n <- if (phase=="original") 1000L else 5000L
        offset <- if (phase=="original") 0L else 40000L
        chunks <- split(seq_len(n), ceiling(seq_len(n)/100))
        jobs <- do.call(c,lapply(seq_along(settings),function(s) {
            lapply(chunks,function(ids) list(scenario=s,offset=offset,ids=ids))
        }))
        results <- if (workers>1L) parallel::parLapplyLB(pool,jobs,task) else lapply(jobs,task)
        d <- do.call(rbind,results)
        d <- d[order(d$scenario,d$degree,d$rep),]
        write.csv(d,file.path(out,paste0("rct_",phase,".csv")),row.names=FALSE)
        summaries[[phase]] <- summarize(d,phase)
        write.csv(do.call(rbind,summaries),file.path(out,"rct_summary.csv"),row.names=FALSE)
        message(phase, ": ", n, " randomized trial replicates per setting")
    }
}
run()
