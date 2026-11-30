# Tables and operating characteristics of the twelve primary estimators.
# Supply a replicate CSV (plain or gzipped) and an optional output directory.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))))
args <- commandArgs(TRUE)
input <- if (length(args)) args[1] else file.path(here, "reference", "replicates.csv.gz")
out <- if (length(args)>1) args[2] else "results"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dat <- read.csv(input, fileEncoding="UTF-8-BOM")
method <- c("trial_gls","raw_gls","AIPW_R","Gao_paper_ACW","Gao_official_acw.lasso","design_gls",
            "design_gls_B05","design_REML","design_REML_95","design_L1_1345","design_L1_196","design_L1_EB")
labels <- c("Trial-only GLS","Raw GLS","AIPW-R","Baseline ACW","Direct \\texttt{acw.lasso}","Full GLS",
            "Fixed-$B$ GLS","REML","Thresholded REML","$L_1$, $c=1.345$","$L_1$, $c=1.96$","$L_1$, empirical Bayes")
cells <- data.frame(scenario=c("S0","S1","S2","S2","S3","S4"), degree=c(1,1,1,2,1,1))
cell_labels <- c("S0","S1","S2 linear","S2 quadratic","S3","S4")
dat <- dat[dat$method %in% method,]
dat$scenario <- substr(dat$scenario,1,2)
if ("error" %in% names(dat)) stopifnot(all(dat$error == "ok"))
dat <- dat[order(dat$rep),]
blocks <- split(dat, paste(dat$scenario,dat$degree,dat$method))
group <- function(j, i) blocks[[paste(cells$scenario[j],cells$degree[j],method[i])]]
mcse <- function(x) sd(x)/sqrt(length(x))
rows <- list()
fraction <- matrix(NA_real_,6,6)
for (j in 1:6) {
  trial <- group(j,1)
  stopifnot(length(trial$rep)>1L, !anyDuplicated(trial$rep))
  trial_covered <- abs(trial$estimate) <= trial$halfwidth
  full_change <- group(j,6)$estimate - trial$estimate
  for (i in seq_along(method)) {
    x <- group(j,i)
    stopifnot(identical(x$rep,trial$rep),all(is.finite(x$estimate)),all(is.finite(x$halfwidth)),all(x$halfwidth>0))
    est <- x$estimate
    half <- x$halfwidth
    sq <- est^2
    cover <- abs(est)<=half
    rmse <- sqrt(mean(sq))
    d_mse <- sq-trial$estimate^2
    d_cover <- cover-trial_covered
    rows[[length(rows)+1]] <- data.frame(cells[j,],method=method[i],replicates=nrow(x),
      bias=mean(est),rmse,coverage=mean(cover),width=2*mean(half),
      bias_mcse=mcse(est),rmse_mcse=mcse(sq)/(2*rmse),coverage_mcse=mcse(cover),width_mcse=2*mcse(half),
      mse_difference_vs_trial=mean(d_mse),mse_difference_mcse=mcse(d_mse),
      coverage_difference_vs_trial=mean(d_cover),coverage_difference_mcse=mcse(d_cover),
      lower_limit_positive_null=mean(est>half),lower_limit_positive_at_025=mean(est+.25>half),
      lower_limit_positive_at_05=mean(est+.5>half))
    if (i >= 7) {
      keep <- abs(full_change)>1e-12
      r <- (est-trial$estimate)[keep]/full_change[keep]
      stopifnot(all(r >= -1e-7 & r <= 1+1e-7))
      fraction[i-6,j] <- mean(r)
    }
  }
}
results <- do.call(rbind,rows)
write.csv(results,file.path(out,"performance.csv"),row.names=FALSE)
for (first in c(1,3,5)) {
  cells_here <- first+(0:1)
  hdr <- cell_labels[cells_here]
  lines <- c("\\begin{table}[!htbp]\\centering",
    sprintf("\\caption{Treatment-effect operating characteristics in %s and %s.}\\label{tab:sim-supp-%d}",hdr[1],hdr[2],first-1),
    "\\small\\setlength{\\tabcolsep}{3.5pt}","\\begin{tabular}{@{}lrrrr@{\\quad}rrrr@{}}\\toprule",
    sprintf("& \\multicolumn{4}{c}{%s} & \\multicolumn{4}{c}{%s}\\\\",hdr[1],hdr[2]),
    "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
    "Method & Bias & RMSE & Cov.\\ (\\%) & Width & Bias & RMSE & Cov.\\ (\\%) & Width\\\\\\midrule")
  for (i in seq_along(method)) {
    row <- labels[i]
    for (j in cells_here) {
      r <- results[(j-1)*length(method)+i,]
      x <- unlist(r[c("bias","rmse","coverage","width")])
      x[abs(x)<.0005] <- 0
      row <- c(row,sprintf("%.3f",x[1:2]),sprintf("%.1f",100*x[3]),sprintf("%.3f",x[4]))
    }
    if (i==6) lines <- c(lines,"\\midrule")
    lines <- c(lines,paste0(paste(row,collapse=" & "),"\\\\"))
  }
  writeLines(c(lines,"\\bottomrule\\end{tabular}","\\end{table}"),file.path(out,sprintf("table_%d.tex",first-1)))
}
contrasts <- rbind(c(1,6,1,1),c(2,6,2,2),c(4,6,3,6),c(5,8,5,6),c(5,7,5,1),c(6,2,6,6),c(1,5,1,1))
caption <- c("Full versus trial only","Full versus raw","Full, quadratic versus linear","REML versus full",
             "Fixed-$B$ versus trial only","Raw versus full","Direct \\texttt{acw.lasso} versus trial only")
lines <- c("\\begin{tabular}{@{}llrrr@{}}\\toprule",
           "Setting & Contrast & $10^3\\Delta$MSE & $\\Delta$Coverage (pp) & $10^3\\Delta$Width\\\\\\midrule")
for (k in seq_len(nrow(contrasts))) {
  q <- contrasts[k,]
  a <- group(q[1],q[2])
  b <- group(q[3],q[4])
  stopifnot(identical(a$rep,b$rep))
  delta <- cbind(1000*(a$estimate^2-b$estimate^2),
                 100*((abs(a$estimate)<=a$halfwidth)-(abs(b$estimate)<=b$halfwidth)),
                 2000*(a$halfwidth-b$halfwidth))
  vals <- sprintf("%+.2f (%.2f)",colMeans(delta),apply(delta,2,mcse))
  lines <- c(lines,paste0(paste(c(cells$scenario[q[1]],caption[k],vals),collapse=" & "),"\\\\"))
}
writeLines(c(lines,"\\bottomrule\\end{tabular}"),file.path(out,"paired_table.tex"))
# An annotated matrix shows the mean fraction of the full adjustment retained.
pdf(file.path(out,"adjustment_retained.pdf"),6.6,2.9,useDingbats=FALSE,title="Mean adjustment retained")
par(mar=c(.3,8.1,2.1,.3),xaxs="i",yaxs="i",family="Helvetica")
plot.new()
plot.window(c(.5,6.5),c(6.5,.5))
palette <- colorRampPalette(c("#EFF6F6","#86B8BD","#195E70"))(101)
for (i in 1:6) for (j in 1:6) {
  v <- fraction[i,j]
  bg <- if (is.finite(v)) palette[1+round(100*pmin(1,pmax(0,v)))] else "#F0F0F0"
  rect(j-.5,i-.5,j+.5,i+.5,col=bg,border="white")
  text(j,i,if (is.finite(v)) sprintf("%.0f%%",100*v) else "N/A",cex=.85,col=if(is.finite(v) && v>.64) "white" else "#26383D")
}
axis(3,at=1:6,labels=cell_labels,tick=FALSE,line=-.4,cex.axis=.70)
axis(2,at=1:6,labels=c("Fixed B","REML","Thresholded REML","L1, c = 1.345","L1, c = 1.96","L1, empirical Bayes"),
     tick=FALSE,las=2,line=-.4,cex.axis=.76)
invisible(dev.off())
message("Recomputed 72 method summaries and paired comparisons.")


# The panels use the five GLS rules and the six scenario-by-basis combinations.
shown <- c("trial_gls", "raw_gls", "design_gls", "design_gls_B05", "design_REML")
titles <- c("Root mean squared error", "Coverage (%)", "Mean interval width")
colors <- c("#494949", "#A14816", "#18679D", "#34775F", "#7A508D")
symbol <- c(16, 15, 17, 18, 3)
pdf(file.path(out, "performance.pdf"), width=8.3, height=3.55,
    title="Paired simulation operating characteristics", useDingbats=FALSE)
layout(rbind(1:3, rep(4L, 3L)), heights=c(8, 1))
par(mar=c(2.6, 3.5, .3, .3), mgp=c(2.15,.6,0), las=1, bty="l")
for (i in seq_along(titles)) {
  field <- c("rmse", "coverage", "width")[i]
  values <- sapply(shown, function(m) results[[field]][results$method==m])
  if (field=="coverage") values <- 100*values
  limits <- range(values)
  if (field=="coverage") limits <- range(limits, 0, 100)
  plot(0, type="n", xlim=c(.5,6.5), ylim=limits, xaxt="n", xlab="", ylab=titles[i])
  axis(1, at=1:6, labels=c("S0", "S1", "S2 L", "S2 Q", "S3", "S4"), cex.axis=.8)
  if (field=="coverage") abline(h=95, lty=3, col="grey60")
  for (k in seq_along(shown))
    points(seq_len(6)+(k-3)*.13, values[,k], pch=symbol[k], col=colors[k])
}
par(mar=rep(0,4))
plot.new()
legend("center", legend=c("Trial-only GLS","Raw GLS","Full GLS","Fixed-B GLS","REML"),
       col=colors, pch=symbol, horiz=TRUE, bty="n", cex=.84)
invisible(dev.off())
