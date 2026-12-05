# Draw three method diagrams and the eleven treatment-effect estimates in Figure S6.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script))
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
  data <- read.csv(file.path(here, "simulation", "reference", "method_intervals.csv"))
  ink <- "#203641"
  interval <- "#15535E"
  par(mar = rep(0, 4), family = "sans", xaxs = "i", yaxs = "i", col = ink)
  plot.new()
  plot.window(c(-2, 414), c(-17, 278))
  text(0, 268, "Method", adj = 0, font = 2)
  text(c(207, 307, 369), 268, c("Treatment effect", "Estimate", "95% CI"), font = 2)
  segments(0, 258, 409, 258, col = "#889296")
  axis_x <- function(value) 147 + 250 * value
  segments(axis_x(0), 253, axis_x(0), 4, col = "#738084", lty = 2)
  y <- c(228, 211, 178, 161, 144, 127, 86, 69, 52, 35, 18)
  text(0, c(245,194,103), c("RCT-only", "External-control comparators", "Design-weighted Borrowing GLS"), font=3, adj=0)
  segments(0, 115, 409, 115, col = "#CCD5D6")
  text(7, y[1:2], data$method[1:2], adj=0)
  text(0, y[3:6], data$method[3:6], adj=0)
  text(7, y[7:11], c("B = 0 (full borrowing)", "B = 0.25", "B = 0.50",
                      expression(B %->% infinity~"(RCT-only GLS)"), "Test-and-pool (TAP)"), adj=0)
  segments(axis_x(data$lower), y, axis_x(data$upper), y, lwd = 1.35, col = interval)
  for (limit in list(data$lower, data$upper)) {
    segments(axis_x(limit), y - 2.3, axis_x(limit), y + 2.3, col = interval)
  }
  points(axis_x(data$estimate), y, pch = 16, cex = .82, col = interval)
  text(307, y, sprintf("%.3f", data$estimate))
  text(369, y, sprintf("[%.3f, %.3f]", data$lower, data$upper))
  ticks <- seq(0, .5, by=.1)
  segments(axis_x(-.05), 4, axis_x(.52), 4)
  segments(axis_x(ticks), 4, axis_x(ticks), 1)
  text(axis_x(ticks), -6, c("0", "0.1", "0.2", "0.3", "0.4", "0.5"), cex=.85)
}

# Dimensions are in inches. The graphic is scaled to the manuscript text width.
panels <- list(sampling_structure=draw_sampling, recruitment_discrepancy=draw_projection,
               gls_borrowing=draw_gls, borrowing_methods=draw_methods)
height <- c(3.64, 2.56, 2.95, 4.55)
for (i in seq_along(panels)) {
  cairo_pdf(file.path(out, paste0(names(panels)[i], '.pdf')), width=6.4, height=height[i],
            family='sans', pointsize=10, symbolfamily=cairoSymbolFont('sans', usePUA=FALSE))
  tryCatch(panels[[i]](), finally=dev.off())
}
