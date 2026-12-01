# Summarize the six paired scenario-by-basis combinations in the archived simulation.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
args <- commandArgs(trailingOnly=TRUE)
input <- if (length(args)) args[1L] else file.path(here, "reference", "replicates.csv.gz")
if (length(args)) message("Tabulating supplied simulation file: ", basename(input)) else
  message("Tabulating archived replicates. To tabulate a refit, supply its CSV or CSV.gz file as the first argument.")
out <- file.path(here, "results", "informative_sampling")
tex <- file.path(out, "design_results.tex")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(input)
methods <- c("trial_gls","raw_gls","AIPW_R","Gao_paper_ACW","Gao_official_acw.lasso","design_gls","design_gls_B05")
cells <- data.frame(setting=c("S0","S1","S2","S2","S3","S4"), degree=c(1,1,1,2,1,1),
                    label=c("S0","S1","S2 linear","S2 quadratic","S3","S4"))
d <- d[d$method %in% methods,]
d$scenario <- substr(d$scenario,1,2)
stopifnot(!anyDuplicated(d[c("scenario","degree","rep","method")]),
          all(is.finite(d$estimate)),all(is.finite(d$halfwidth)),all(d$halfwidth>0))
results <- vector("list",nrow(cells))
lines <- character()
for (j in seq_len(nrow(cells))) {
  cell <- d[d$scenario==cells$setting[j] & d$degree==cells$degree[j],]
  results[[j]] <- do.call(rbind,lapply(methods,function(m) {
    z <- cell[cell$method==m,]
    stopifnot(identical(sort(z$rep),seq_len(1000L)))
    data.frame(setting=cells$label[j],method=m,bias=mean(z$estimate),
      rmse=sqrt(mean(z$estimate^2)),coverage=100*mean(abs(z$estimate)<=z$halfwidth),
      mean_width=2*mean(z$halfwidth))
  }))
  metrics <- c("bias","rmse","coverage","mean_width")
  for (k in seq_along(metrics)) {
    value <- results[[j]][[metrics[k]]]
    if (k!=3L) value[abs(value)<.0005] <- 0
    number <- sprintf(if(k==3L) "%.1f" else "%.3f",value)
    number <- paste0("\\(",number,"\\)")
    row <- c(if(k==1L)cells$label[j] else "",c("Bias","RMSE","Coverage","Width")[k],number)
    lines <- c(lines,paste0(paste(row,collapse=" & "),"\\\\",if(k==4L && j<nrow(cells))"[3pt]" else ""))
  }
}
write.csv(do.call(rbind,results),file.path(out,"six_cell_performance.csv"),row.names=FALSE)
writeLines(lines,tex)
