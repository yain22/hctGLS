# Recreate the clinical projection and missing-outcome figure from aggregate results.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
clinical <- here
plots <- file.path(here, "results")
dir.create(plots, recursive = TRUE, showWarnings = FALSE)
changes <- read.csv(file.path(clinical,"results","paired_changes.csv"))
contrast_labels <- c("Weighted minus raw, original basis" = "Response weighting minus unit weights",
                     "Quadratic minus original, weighted" = "Added curvature minus original basis")
if (nrow(changes) != length(contrast_labels) || !setequal(changes$contrast, names(contrast_labels)))
  stop("The clinical figure needs one row for each named paired contrast.")
changes <- changes[match(names(contrast_labels), changes$contrast), , drop = FALSE]

ink <- "#22363D"
color <- c("#586C76", "#AD572B", "#147278")

env <- read.csv(file.path(clinical,"results","missing_outcome_envelope.csv"))
fit <- subset(read.csv(file.path(clinical,"results","summaries.csv")), summary == "Response-weighted")
stopifnot(nrow(fit) == 1, nrow(env) == 1)
pdf(file.path(plots,"clinical_projection.pdf"), 7.15, 2.66, title = "Paired clinical projections and sensitivity",
    useDingbats = FALSE, pointsize = 9)
par(mfrow=c(1,2), mar=c(3.5,1.0,2.05,1.0), mgp=c(1.9,.52,0), tcl=-.22, cex=1,
    bty="n", xaxs="i", yaxs="i", col.axis=ink, col.lab=ink)
plot.new()
plot.window(c(-.015,.014), c(-.4,1.65))
axis(1, at=c(-.01,0,.01), labels=c("-0.01","0","0.01"))
mtext("Change in standardized prediction (pp)",1,1.8)
mtext("(a) Paired changes on measured records",3,.6,adj=0,font=2,cex=.94)
abline(v=0,lty=3,col="#929FA2")
for (i in 1:2) {
  yy <- 2-i
  with(changes[i,], {
    segments(lower,yy,upper,yy,col=color[3],lwd=1.5)
    segments(c(lower,upper),yy-.075,c(lower,upper),yy+.075,col=color[3])
    points(change,yy,pch=16,col=color[3],cex=1.1)
  })
  text(-.014,yy+.28,contrast_labels[i],
       adj=0,cex=.90,col=ink)
}
par(mar=c(3.5,5.15,2.05,.70))
delta <- seq(-.27,.27,length.out=251)
gap <- fit$adjusted_gap
slope <- env$constant_shift_multiplier
plot(delta,gap+slope*delta,type="n",xlab="Assumed missing-outcome shift (pp)",ylab="",
     ylim=c(-.30,.40),axes=FALSE)
rect(-.27,-.25,.27,.25,col="#E2F0EE",border=NA)
axis(1,at=seq(-.2,.2,.1)); axis(2,at=c(-.25,0,.25,.40),las=1)
mtext("Adjusted discrepancy (pp)",2,line=3.15)
abline(h=0,v=0,col="#73898D",lty=3)
lines(delta,gap+slope*delta,col=color[2],lwd=1.8)
points(c(0,-gap/slope),c(gap,0),pch=16,col=color[2])
mtext("(b) Sensitivity to unobserved outcomes",3,.6,adj=0,font=2,cex=.94)
invisible(dev.off())
