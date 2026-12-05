# Refit all nine columns of Tables 1 and S3 on shared synthetic trials.
# Rscript refit_recruitment.R [replicates] [workers] [output CSV or CSV.gz]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "..", "..", "R", "test_pool.R"))
source(file.path(here, "R", "test_pool_fits.R"))
args <- commandArgs(trailingOnly=TRUE)
n <- if (length(args)) as.integer(args[1L]) else 1000L
workers <- if (length(args)>1L) as.integer(args[2L]) else 1L
out <- if (length(args)>2L) args[3L] else file.path(here,"results","informative_sampling","refitted.csv.gz")
stopifnot(n>0L,n<100000L,workers>0L)
load_methods <- function(here) {
    impl <- file.path(here,"R")
    source(file.path(impl,"gls_methods.R"),local=.GlobalEnv)
    source(file.path(impl,"aipwr_methods.R"),local=.GlobalEnv)
    source(file.path(impl,"gao_methods.R"),local=.GlobalEnv)
    gao_load_official(file.path(here,"..","..","inst","vendor","SelectiveIntegrative"))
}
settings <- c("S0_covariates","S1_external_selection","S2_projection","S3_trial_selection","S4_shared_selection")
refit <- function(j) {
    RNGkind("Mersenne-Twister","Inversion","Rejection")
    s <- (j-1L) %/% n + 1L
    id <- (j-1L) %% n + 1L
    set.seed(20261119L + s*100000L + id)
    trial <- sample_source(300L,settings[s],"trial")
    trial$A <- sample(rep(0:1,c(100L,200L)))
    external <- sample_source(1000L,settings[s],"external")
    trial$X2 <- trial$X^2
    external$X2 <- external$X^2
    degree <- if(s==3L) 1:2 else 1L
    rows <- lapply(degree,function(k) {
        weighted <- moment_stack(trial,external,k)
        raw <- moment_stack(trial,external,k,design=FALSE)
        gls <- rbind(trial_gls=gls_estimate(weighted,trial_only=TRUE),raw_gls=gls_estimate(raw),
                     design_gls=gls_estimate(weighted),
                     design_gls_B025=gls_estimate(weighted,B=.25),design_gls_B05=gls_estimate(weighted,B=.50))
        basis <- c("X","X2")[seq_len(k)]
        aipw <- fit_aipwr(trial,external,k)
        acw <- gao_paper_acw(trial,external,basis,e=mean(trial$A))
        selective <- gao_official(trial,external,official,basis,e=mean(trial$A))
        lasso <- selective[selective$method=="Gao_official_acw.lasso",]
        stopifnot(nrow(lasso)==1L)
        data.frame(scenario=substr(settings[s],1,2),degree=k,rep=id,
          method=c(rownames(gls),"AIPW_R",acw$method,lasso$method),
          estimate=c(gls[,"estimate"],aipw[["estimate"]],acw$estimate,lasso$estimate),
          halfwidth=c(gls[,"halfwidth"],aipw[["halfwidth"]],qnorm(.975)*c(acw$se,lasso$se)),
          selected_external=c(rep(NA_integer_,nrow(gls)+2L),as.integer(round(nrow(external)*lasso$retained))),
          row.names=NULL)
    })
    do.call(rbind,rows)
}
run <- function() {
    jobs <- seq_len(length(settings)*n)
    if (workers==1L) {
        official <<- load_methods(here)
        return(lapply(jobs,refit))
    }
    cl <- parallel::makeCluster(min(workers,length(jobs)))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterExport(cl,c("here","n","settings","refit","load_methods"))
    parallel::clusterEvalQ(cl,{official <- load_methods(here); NULL})
    parallel::parLapplyLB(cl,jobs,refit)
}
fits <- do.call(rbind,run())
tap <- test_pool_fits(fits)
tap$selected_external <- NA_integer_
fits <- rbind(fits, tap[names(fits)])
stopifnot(nrow(fits)==54L*n,all(is.finite(fits$estimate)),all(is.finite(fits$halfwidth)))
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
con <- if (endsWith(out,".gz")) gzfile(out,"wt") else file(out,"wt")
tryCatch(write.csv(fits,con,row.names=FALSE),finally=close(con))
