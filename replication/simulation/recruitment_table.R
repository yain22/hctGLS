# Summarize the six paired scenario-by-basis combinations in the archived simulation.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
args <- commandArgs(trailingOnly=TRUE)
input <- if (length(args)) args[1L] else file.path(here, "reference", "replicates.csv.gz")
if (length(args)) message("Tabulating supplied simulation file: ", basename(input)) else
  message("Tabulating archived replicates. To tabulate a refit, supply its CSV or CSV.gz file as the first argument.")
out <- file.path(here, "results", "informative_sampling")
tex_dir <- out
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
metrics <- c("bias","rmse","coverage","mean_width")
format_metric <- function(value, metric) {
  if (metric != "coverage") value[abs(value) < .0005] <- 0
  paste0("\\(", sprintf(if (metric == "coverage") "%.1f" else "%.3f", value), "\\)")
}
main_rows <- character()
for (j in seq_len(nrow(cells))) {
  cell <- d[d$scenario==cells$setting[j] & d$degree==cells$degree[j],]
  results[[j]] <- do.call(rbind,lapply(methods,function(m) {
    z <- cell[cell$method==m,]
    stopifnot(identical(sort(z$rep),seq_len(1000L)))
    data.frame(setting=cells$label[j],method=m,bias=mean(z$estimate),
      rmse=sqrt(mean(z$estimate^2)),coverage=100*mean(abs(z$estimate)<=z$halfwidth),
      mean_width=2*mean(z$halfwidth))
  }))
  if (cells$setting[j] == "S2" && cells$degree[j] == 1L) next
  for (k in seq_along(metrics)) {
    number <- format_metric(results[[j]][[metrics[k]]], metrics[k])
    row <- c(if(k==1L)cells$setting[j] else "",c("Bias","RMSE","Coverage","Width")[k],number)
    main_rows <- c(main_rows,paste0(paste(row,collapse=" & "),"\\\\",if(k==4L && j<nrow(cells))"[3pt]" else ""))
  }
}
write.csv(do.call(rbind,results),file.path(out,"six_cell_performance.csv"),row.names=FALSE)
writeLines(main_rows,file.path(tex_dir,"design_results.tex"))

linear <- results[[which(cells$setting == "S2" & cells$degree == 1L)]]
quadratic <- results[[which(cells$setting == "S2" & cells$degree == 2L)]]
method_labels <- c("Trial-only GLS", "Unweighted full GLS", "Hybrid AIPW", "Gao ACW",
                   "Uncapped lasso", "Design full GLS", "Design bounded GLS")
sensitivity_rows <- character(length(methods))
for (j in seq_along(methods)) {
  values <- c(vapply(metrics, function(m) format_metric(linear[[m]][j],m), character(1)),
              vapply(metrics, function(m) format_metric(quadratic[[m]][j],m), character(1)))
  sensitivity_rows[j] <- paste0(paste(c(method_labels[j],values),collapse=" & "),"\\\\")
}
writeLines(sensitivity_rows,file.path(tex_dir,"design_basis_results.tex"))
