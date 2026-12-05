# Draw four conceptual illustrations of sampling, prediction and borrowing.
out <- commandArgs(trailingOnly = TRUE)
if (length(out) != 1L) stop("Supply the output directory for the four illustrations.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

draw_sampling <- function() {
  ink <- "#203641"
  trial <- "#945022"
  external <- "#1B6668"
  rule <- "#BCC6C9"

  par(mar=rep(0,4), family="sans", xaxs="i", yaxs="i", col=ink)
  plot.new()
  plot.window(c(0,100),c(0,100))
  label <- function(x, y, value, size=1, font=1, colour=ink, adj=0.5) {
    text(x,y,value,cex=size,font=font,col=colour,adj=c(adj,0.5))
  }
  down <- function(x,y,at,colour=ink) {
    arrows(x,y,x,at,length=0.063,angle=24,lwd=1.25,col=colour)
  }
  label(50,94,"Eligible population",1.30,2)
  label(50,88.0,expression("Reference law"~~italic(F)),0.92)
  segments(50,84,50,80,col=rule,lwd=1.1)
  segments(25,80,75,80,col=rule,lwd=1.1)
  down(25,80,75); down(75,80,75)
  label(21.6,77.6,expression(pi[R]),.89)
  label(78.4,77.6,expression(pi[E]),.89)

  rect(1,34,49,73,col="#FBF6F0",border=NA)
  rect(51,34,99,73,col="#F1F7F6",border=NA)
  segments(c(1,51),73,c(49,99),73,col=c(trial,external),lwd=2)
  label(25,66.5,"Randomized controlled trial",1.19,2,trial)
  label(75,66.5,"External controls",1.19,2,external)
  label(25,58.8,"Randomize after trial entry",0.96)
  label(75,58.8,"Record each sampled patient's data",0.94)
  label(5,51.5,"Arm",0.85,2,adj=0)
  label(29,51.5,"Baseline",0.85,2)
  label(42,51.5,"Outcome",0.85,2)
  segments(4,48.7,46,48.7,col=rule,lwd=0.7)
  label(5,44.4,"Treatment",0.96,adj=0)
  label(5,37.7,"Control",0.96,adj=0)
  label(29,44.4,expression(italic(X)),1)
  label(29,37.7,expression(italic(X)),1)
  label(42,44.4,expression(italic(Y)^{(1)}),1)
  label(42,37.7,expression(italic(Y)^{(0)}),1)

  label(58,51.5,"Baseline",0.85,2)
  label(73,51.5,"Outcome",0.85,2)
  label(89,51.5,"Design weight",0.85,2)
  segments(53,48.7,97,48.7,col=rule,lwd=0.7)
  label(58,41.5,expression(italic(X)[j]),1)
  label(73,41.5,expression(italic(Y)[j]^{(0)}),1)
  label(89,41.5,expression(1/pi[italic(E)*","*j]),1)

  down(25,33,28,trial); down(75,33,28,external)
  label(25,22.5,"Trial baseline means",1.05,2,trial)
  label(75,22.5,"Design-weighted regression",1.05,2,external)
  label(25,16,"Average the baseline terms over both arms",0.88)
  label(75,16,"Fit coefficients and estimate their covariance",0.86)
  segments(c(25,75),12.3,c(25,75),10,col=rule,lwd=1.15)
  segments(25,10,75,10,col=rule,lwd=1.15)
  down(50,10,7.1)
  label(50,3.4,"Predicted control mean for trial participants",1.07,2)
}


draw_projection <- function() {
  ink <- "#2A3235"
  trial <- "#115F5C"
  external <- "#92304F"
  reference <- "#274170"
  old <- par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "serif", col = ink)
  on.exit(par(old))
  plot.new()
  plot.window(c(-2, 405), c(70, 232))

  arrow <- function(x1, y1, x2, y2, colour, lty = 1, lwd = 1) {
    arrows(x1, y1, x2, y2, length = 0.055, angle = 23,
           col = colour, lty = lty, lwd = lwd)
  }

  # The external sample supplies the regression and both trial arms supply baseline profiles.
  rect(40, 208, 158, 228, col = "#F6F7FA", border = reference)
  text(99, 218, expression("Eligible-population law" ~ italic(F)))
  rect(1, 153, 93, 179, col = "#F2F7F7", border = trial)
  text(47, 171, "Trial participants")
  text(47, 160, expression("Baseline profiles" ~ italic(X)[i]))
  rect(107, 153, 205, 179, col = "#FAF4F6", border = external)
  text(156, 171, "External controls")
  text(156, 159, expression(group("(", list(italic(X)[j], italic(Y)[j]^{(0)}), ")")))
  arrow(99, 208, 47, 179, trial)
  arrow(99, 208, 156, 179, external)
  text(63, 197, expression(pi[R]), col = trial)
  text(141, 197, expression(pi[E]), col = external)

  rect(104, 113, 208, 135, col = "#FBF6F8", border = external)
  text(156, 124, expression("Fitted" ~ italic(h)(x)^plain(T) * hat(gamma)[E]))
  arrow(156, 153, 156, 135, external)
  text(162, 144, expression(italic(d)[j] == italic(c) / pi[E * "," * j] * "," ~~ italic(c) > 0),
       adj = 0, cex = 0.76, col = external)
  rect(14, 74, 198, 103, col = "#F6F7F7", border = ink)
  text(93, 88.5, expression(italic(M) == frac(1, italic(n)[R])), adj = c(1, 0.5))
  text(100, 89, expression(Sigma), cex = 1.35)
  text(100, 98.5, expression(italic(n)[R]), cex = 0.65)
  text(100, 78.5, expression(italic(i) == 1), cex = 0.65)
  text(107, 89, expression(italic(h)(italic(X)[i])^plain(T) * hat(gamma)[E]),
       adj = c(0, 0.5))
  arrow(47, 153, 47, 103, trial)
  text(52, 118, "both arms", adj = 0, cex = 0.85, col = trial)
  arrow(156, 113, 156, 103, external)

  # Projection and perpendicular residual under the eligible-population law F.
  segments(158, 218, 222, 218, lty = 3, col = reference)
  text(228, 218, expression(italic(E)[F] * group("{", italic(h)(italic(X)) * epsilon, "}") == 0),
       adj = 0, col = reference)
  polygon(c(223, 371, 398, 250), c(136, 136, 159, 159),
          col = "#EFF1F6", border = "#7084A9")
  arrow(252, 148, 330, 197, ink, lwd = 1.5)
  arrow(252, 148, 330, 148, reference, lwd = 1.5)
  arrow(330, 148, 330, 197, ink, lty = 2, lwd = 1.5)
  lines(c(322, 322, 330), c(148, 156, 156), col = ink)
  text(330, 205, expression(italic(Y)^{(0)}))
  text(340, 175, expression(epsilon))
  text(286, 141, expression(italic(q)[F](italic(X))), col = reference)
  text(355, 145, expression(italic(S)), col = reference)
  arrow(208, 124, 227, 121, external, lty = 2)
  text(232, 121, expression(italic(q)[F](x) == italic(h)(x)^plain(T) * gamma[F]),
       adj = 0, cex = 0.91)
  text(232, 105, expression(italic(S) == plain(span) *
         group("{", list(italic(h)[1], plain("..."), italic(h)[p]), "}")),
       adj = 0, cex = 0.91)
}


draw_gls <- function() {
  ink <- "#203641"
  teal <- "#1B6668"
  trial <- "#945022"
  layout(matrix(1:2,nrow=1), widths=c(1,1))
  par(mar=c(3.40,3.55,2.35,0.70), family="sans", las=1, xaxs="i", yaxs="i",
      col.axis=ink, col.lab=ink, mgp=c(2.12,0.45,0),tcl=-0.20)
  observed <- c(5,6)
  variance <- c(0.20,0.10)^2
  fit <- weighted.mean(observed,1/variance)
  distance <- sqrt(sum((observed-fit)^2/variance))
  plot(NA,xlim=c(4.05,6.16),ylim=c(4.97,6.49),asp=1,axes=FALSE,xlab="",ylab="")
  axis(1,at=c(4.5,5,5.5,6),cex.axis=0.87,col=ink)
  axis(2,at=c(5,5.5,6,6.5),cex.axis=0.87,col=ink)
  mtext("Trial control mean",1,1.9,cex=.91)
  mtext("External prediction",2,2.42,las=0,cex=.91)

  phi <- seq(0,2*pi,length.out=501)
  for (radius in distance*c(0.5,1)) {
    lines(observed[1]+radius*sqrt(variance[1])*cos(phi),
          observed[2]+radius*sqrt(variance[2])*sin(phi),col="#84969A",lwd=1.05)
  }
  abline(a=0,b=1,lwd=1.3,col=teal)
  segments(observed[1],observed[2],fit,fit,lty=2,lwd=1.1,col=ink)
  points(observed[1],observed[2],pch=16,cex=1.05,col=ink)
  text(observed[1]-0.04,observed[2]+0.10,"Observed (5, 6)",cex=.80,col=ink)
  points(fit,fit,pch=23,bg=trial,col=trial,cex=1.18)
  text(5.83,5.61,"GLS  5.8",cex=.84,col=trial)
  text(5.14,5.25,"Equal means",srt=45,cex=.77,col=teal)
  mtext("(a) Fitting a common mean",3,line=.65,adj=0,font=2,cex=.94,col=ink)

  par(mar=c(3.40,3.3,2.35,.4))
  ratio <- seq(0,3,length.out=301)
  retained <- function(r) 100/(1+r^2)
  plot(NA,xlim=c(-.06,3.05),ylim=c(-2,107),axes=FALSE,xlab="",ylab="")
  abline(h=c(0,50,100),col="#E2E6E7",lwd=.8)
  for(r in c(1,2)) {
    segments(r,0,r,retained(r),lty=3,col="#859599")
    segments(0,retained(r),r,retained(r),lty=3,col="#859599")
  }
  axis(1,at=0:3,cex.axis=.87,col=ink)
  axis(2,at=c(0,20,50,100),cex.axis=.87,col=ink)
  mtext(expression("Working SD / gap SE"~~(kappa/s["*"])),1,1.9,cex=.91)
  mtext("Full adjustment retained (%)",2,2.15,las=0,cex=.91)
  lines(ratio,retained(ratio),col=teal,lwd=2.1)
  points(0:2,retained(0:2),pch=c(15,16,17),col=teal,cex=1.03)
  text(0.11,102,"100%",adj=0,cex=.83,col=ink)
  text(1.14,53.4,"50%",adj=0,cex=.83,col=ink)
  text(2.12,24.4,"20%",adj=0,cex=.83,col=ink)
  mtext("(b) Weight on the full adjustment",3,line=.65,adj=0,font=2,cex=.94,col=ink)
}


draw_methods <- function() {
  ink <- "#203641"
  muted <- "#53666D"
  external <- "#1B6668"
  trial <- "#945022"
  pale <- "#C2DBD9"
  rule <- "#CCD5D6"
  old <- par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans")
  on.exit(par(old))
  plot.new()
  plot.window(xlim = c(0, 100), ylim = c(0, 100))

  y <- seq(87.1, 13.3, length.out = 7)
  text(c(0.7, 24.8, 50.4), 97.2, c("Method", "Control data", "Treatment-effect calculation"),
       adj = 0, font = 2, cex = 1.00, col = ink)
  segments(0.7, 93.7, 99.3, 93.7, col = ink, lwd = 1.15)
  segments(0.7, (y[-1] + y[-7])/2, 99.3, (y[-1] + y[-7])/2, col = rule)
  segments(0.7, 7.2, 99.3, 7.2, col = rule)
  name <- c("Trial-only GLS", "Unweighted full GLS", "Hybrid AIPW", "Gao ACW",
            "Uncapped lasso", "Design full GLS", "Design bounded GLS")
  explanation <- c(
    "Adjust the randomized contrast for baseline\ndifferences between the trial arms.",
    "Fit the external regression with unit weights.\nUse its trial-average prediction in full GLS.",
    "Fit the control regression to pooled controls.\nWeight control residuals using the estimated\nprobability of trial membership.",
    "Match external covariate totals to trial totals.\nUse all external controls in the weighted\nresidual correction.",
    "Select external controls by adaptive lasso.\nTheir weighted residuals adjust the trial\ntreatment estimate.",
    "Fit the external regression with inverse inclusion\nweights. Use its trial-average prediction in full\nGLS, with zero discrepancy allowance.",
    "Use the same design-weighted prediction. Set\nB = 0.5 to attenuate the full GLS adjustment\nand allow for bias in the interval.")
  text(0.7, y, name, adj = 0, font = 2, cex = 0.99, col = ink)
  text(50.4, y, explanation, adj = 0, cex = 0.98, col = ink)

  # The treated patients contribute to every contrast; only control inputs are drawn.
  xx <- rep(c(26.2, 30.3, 34.4), each = 2)
  yy <- rep(c(-1.65, 1.65), times = 3)
  points(xx, y[1] + yy, pch = 24, cex = 1.13, col = trial, bg = "#EDCBB5")

  # These three GLS fits produce one trial-standardized prediction.
  # The last two have the same control inputs and differ in their use of that prediction.
  external_fit <- function(at, size) {
    points(xx, at + yy, pch = 21, cex = size, col = external, bg = pale)
    segments(36.2, at + c(-1.65, 1.65), 39.6, at, col = external, lwd = 1.05)
    arrows(39.6, at, 43.1, at, length = 0.05, angle = 23, col = external)
    points(44.8, at, pch = 23, cex = 1.38, col = external, bg = external)
  }
  design_sizes <- sqrt(c(0.78, 2.35, 1.42, 3.05, 0.96, 1.85))
  external_fit(y[2], 1.20)
  external_fit(y[6], design_sizes)
  external_fit(y[7], design_sizes)

  xx <- rep(c(26.2, 31.0, 35.8, 40.6, 45.4), each = 2)
  yy <- rep(c(-1.65, 1.65), times = 5)
  concurrent <- c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE)
  points(xx[concurrent], y[3] + yy[concurrent], pch = 24, cex = 1.13,
         col = trial, bg = "#EDCBB5")
  points(xx[!concurrent], y[3] + yy[!concurrent], pch = 21, cex = 1.18,
         col = external, bg = pale)
  points(c(26.2, 31.0, 35.8, 40.6, 45.4), rep(y[4], 5), pch = 21, col = external,
         bg = pale, cex = sqrt(c(1.5, 3.0, 1.0, 2.1, 0.7)))
  selected <- c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
  points(xx[selected], y[5] + yy[selected], pch = 21, cex = 1.25, col = external, bg = external)
  points(xx[!selected], y[5] + yy[!selected], pch = 4, cex = 0.94, col = muted)
  points(c(1.8, 31.3, 58.0), rep(2.9, 3), pch = c(24, 21, 23), cex = 1.10,
         col = c(trial, external, external), bg = c("#EDCBB5", pale, external))
  text(c(3.9, 33.4, 60.1), 2.9, c("Concurrent control", "External control", "Trial-average prediction"),
       adj = 0, cex = 0.90, col = ink)
}

# Dimensions are in inches. The graphic is scaled to the manuscript text width.
panels <- list(sampling_structure=draw_sampling, recruitment_discrepancy=draw_projection,
               gls_borrowing=draw_gls, borrowing_methods=draw_methods)
height <- c(3.64, 2.56, 2.95, 4.92)
for (i in seq_along(panels)) {
  cairo_pdf(file.path(out, paste0(names(panels)[i], '.pdf')), width=6.4, height=height[i],
            family='sans', pointsize=10, symbolfamily=cairoSymbolFont('sans', usePUA=FALSE))
  tryCatch(panels[[i]](), finally=dev.off())
}
