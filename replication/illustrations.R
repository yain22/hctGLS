# Recreate the four explanatory diagrams in the supplementary material.
out <- commandArgs(trailingOnly = TRUE)
if (length(out) != 1L) stop("Supply the output directory for the four supplementary figures.")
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
  ink <- "#203641"
  teal <- "#1B6668"
  trial <- "#945022"
  layout(matrix(1:2,nrow=1),widths=c(0.97,1.18))
  par(mar=c(.45,.15,2.0,.45),family="sans",xaxs="i",yaxs="i")
  plot.new()
  plot.window(c(0,1),c(0,1))
  mtext("(a) Fitting the reference regression",3,.44,adj=0,cex=.93,font=2,col=ink)
  polygon(c(.04,.71,.98,.32),c(.16,.16,.43,.43),col="#E8EEED",border="#9BAEAC")
  origin <- c(.20,.30)
  foot <- c(.67,.30)
  top <- c(.67,.84)
  arrow <- function(a,b,colour,lty=1) arrows(a[1],a[2],b[1],b[2],length=.077,
                                               angle=23,col=colour,lwd=1.65,lty=lty)
  arrow(origin,top,ink)
  arrow(origin,foot,teal)
  arrow(foot,top,trial,2)
  lines(c(.62,.62,.67),c(.30,.355,.355),col=ink,lwd=.85)
  text(.52,.82,expression(italic(Y)^{(0)}),cex=1.03,col=ink)
  text(.37,.237,expression(italic(q)[F](X)),cex=1.02,col=teal)
  text(.86,.58,expression(epsilon),cex=1.22,col=trial)
  text(.48,.07,"Span of the fitted terms",cex=.91,col=ink)

  par(mar=c(.45,.32,2.0,.18))
  plot.new()
  plot.window(c(0,1),c(0,1))
  mtext("(b) Changing who enters the trial",3,.44,adj=0,cex=.93,font=2,col=ink)
  outcome <- c(4,6)
  eligible <- c(.5,.5)
  entry <- c(.1,.3)
  entrants <- eligible*entry / sum(eligible*entry)
  prediction <- sum(eligible*outcome)
  control_mean <- sum(entrants*outcome)
  shade <- c("#C5DDDA","#E7CDB2")
  bar <- function(y,population,name) {
    text(.02,y+.109,name,adj=0,col=ink,font=2,cex=.88)
    cut <- c(0,cumsum(population))
    for (j in 1:2) {
      rect(.02+.95*cut[j],y-.062,.02+.95*cut[j+1],y+.062,
           col=shade[j],border="white")
      text(.02+.95*mean(cut[c(j,j+1)]),y,sprintf("%d (%.0f%%)",outcome[j],100*population[j]),
           cex=.88,col=ink)
    }
  }
  bar(.77,eligible,"Eligible population")
  bar(.49,entrants,"Trial entrants")
  text(.495,.33,"Control outcome (population share)",cex=.84,col=ink)
  xpred <- .26
  xtrial <- .75
  arrows(xtrial,.166,xpred,.166,length=.08,angle=23,col=ink,lwd=1.45)
  text(.505,.218,bquote("Prediction error"~~delta[P] == .(prediction-control_mean)),
       cex=.90,col=ink)
  text(xpred,.067,sprintf("Prediction  %.0f",prediction),cex=.86,col=teal)
  text(xtrial,.067,sprintf("Trial mean  %.1f",control_mean),cex=.86,col=trial)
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
height <- c(3.64, 2.45, 2.95, 4.92)
for (i in seq_along(panels)) {
  cairo_pdf(file.path(out, paste0(names(panels)[i], '.pdf')), width=6.4, height=height[i],
            family='sans', pointsize=10, symbolfamily=cairoSymbolFont('sans', usePUA=FALSE))
  tryCatch(panels[[i]](), finally=dev.off())
}
