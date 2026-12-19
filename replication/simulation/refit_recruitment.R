# Refit the borrowing methods and the RCT-only GLS endpoint on shared simulated trials.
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
    # Keep the scenario seed blocks disjoint for optional runs above 10,000 replicates.
    block <- (id-1L) %/% 10000L
    set.seed(42000000L + s*10000L + id + block*50000L)
    trial <- sample_source(450L,settings[s],"trial")
    trial$A <- sample(rep(0:1,c(150L,300L)))
    external <- sample_source(1000L,settings[s],"external")
    degree <- if(s==3L) 1:2 else 1L
    rows <- lapply(degree,function(k) {
        weighted <- moment_stack(trial,external,k)
        raw <- moment_stack(trial,external,k,design=FALSE)
        gls <- rbind(trial_gls=gls_estimate(weighted,trial_only=TRUE),raw_gls=gls_estimate(raw),
                     design_gls=gls_estimate(weighted),
                     design_gls_B025=gls_estimate(weighted,B=.25),design_gls_B05=gls_estimate(weighted,B=.50))
        basis <- study_basis(trial, k)
        joint_variance <- gls["trial_gls", "se"]^2
        aipw <- fit_aipwr(trial,external,k)
        acw <- gao_paper_acw(trial,external,basis,e=mean(trial$A))
        selective <- gao_official(trial,external,official,basis,e=mean(trial$A))
        lasso <- selective[selective$method=="Gao_official_acw.lasso",]
        stopifnot(nrow(lasso)==1L)
        methods <- c(rownames(gls),"AIPW_R",acw$method,lasso$method)
        data.frame(scenario=substr(settings[s],1,2),degree=k,rep=id,
          method=methods,
          estimate=c(gls[,"estimate"],aipw[["estimate"]],acw$estimate,lasso$estimate),
          halfwidth=c(gls[,"halfwidth"],aipw[["halfwidth"]],qnorm(.975)*c(acw$se,lasso$se)),
          selected_external=c(rep(NA_integer_,nrow(gls)+2L),as.integer(round(nrow(external)*lasso$retained))),
          rct_joint_variance=c(joint_variance, rep(NA_real_, nrow(gls)+2L)),
          gap_z=ifelse(methods == "design_gls",
                       adjusted_control_gap(weighted)[["z"]], NA_real_),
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
tap <- test_pool_fits(fits, test_level = .50)
tap$selected_external <- NA_integer_
tap$rct_joint_variance <- NA_real_
tap$gap_z <- NA_real_
fits <- rbind(fits, tap[names(fits)])
stopifnot(nrow(fits)==54L*n,all(is.finite(fits$estimate)),all(is.finite(fits$halfwidth)))
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
con <- if (endsWith(out,".gz")) gzfile(out,"wt") else file(out,"wt")
tryCatch(write.csv(fits,con,row.names=FALSE),finally=close(con))
