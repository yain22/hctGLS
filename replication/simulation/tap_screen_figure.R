# Figure S7. Run tap_screen_sensitivity.R first, then run this script.
# Arguments: summary CSV, output directory. A TeX installation also produces the PDF.
args <- commandArgs(TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
here <- dirname(normalizePath(script))
folder <- file.path(here, "results", "screen_sensitivity")
input <- if (length(args)) args[1L] else file.path(folder, "tap_screen_sensitivity.csv")
out <- if (length(args) >= 2L) args[2L] else dirname(input)
data <- subset(read.csv(input), setting != "Overall")
levels <- c(.01, .05, .10, .20, .30, .40, .50, .75)
groups <- paste0("S", 0:4)
titles <- c("Selection on baseline covariates", "Outcome-dependent external sampling",
            "Quadratic control regression", "Outcome-dependent trial entry",
            "Shared outcome-dependent selection")
stopifnot(!anyDuplicated(data[c("setting","screen_level")]), nrow(data) == 40L,
          all(is.finite(data$coverage_pct) & data$coverage_pct >= 0 & data$coverage_pct <= 100),
          all(data$replicates == 1000L))
bottom <- min(92, 2 * floor(min(data$coverage_pct) / 2))
ticks <- sort(unique(c(bottom, 95, if (bottom >= 90) 98 else pretty(c(bottom, 100), 4), 100)))
ticks <- ticks[ticks >= bottom & ticks <= 100]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(out)
setwd(out)
plot <- c("\\begin{tikzpicture}[x=1cm,y=1cm,font=\\footnotesize]",
          "\\definecolor{tapcurve}{HTML}{185D68}", "\\definecolor{tapmark}{HTML}{A64921}")
point <- function(x,y) sprintf("(%.4f,%.4f)", x,y)
append_line <- function(...) plot <<- c(plot, paste0(...))
for (i in seq_along(groups)) {
  x0 <- 1.15 + 7.0 * ((i-1L) %% 2L)
  y0 <- 7.05 - 3.34 * ((i-1L) %/% 2L)
  xp <- function(pct) x0 + pct * 5.65 / 75
  yp <- function(pct) y0 + (pct-bottom) * 2.15 / (100-bottom)
  s <- data[data$setting == groups[i], ]
  s <- s[order(s$screen_level), ]
  stopifnot(identical(s$screen_level, levels))
  append_line("\\node[anchor=west,inner sep=0pt] at ", point(x0,yp(100)+.32),
              " {\\textbf{", groups[i], "}\\enspace ",titles[i],"};")
  for (v in ticks) {
    if (v > bottom) {
      pen <- if (v == 95) "black!65,densely dashed" else "black!15"
      append_line("\\draw[",pen,"] ",point(x0,yp(v))," -- ",point(xp(75),yp(v)),";")
    }
    append_line("\\node[anchor=east,inner sep=2pt,font=\\scriptsize] at ",point(x0,yp(v))," {",v,"};")
  }
  append_line("\\draw[black!65] ",point(xp(75),y0)," -- ",point(x0,y0)," -- ",point(x0,yp(100)),";")
  for (v in c(0,25,50,75)) {
    append_line("\\draw[black!65] ",point(xp(v),y0)," -- ",point(xp(v),y0-.06),";")
    append_line("\\node[below,inner sep=2pt,font=\\scriptsize] at ",point(xp(v),y0-.06)," {",v,"};")
  }
  coords <- point(xp(100*s$screen_level),yp(s$coverage_pct))
  append_line("\\draw[tapcurve,line width=0.85pt] ", paste(coords, collapse=" -- "),";")
  for (p in coords) append_line("\\fill[tapcurve] ",p," circle[radius=1.45pt];")
  x <- xp(50)
  y <- yp(s$coverage_pct[s$screen_level == .50])
  append_line("\\filldraw[fill=tapmark,draw=white,line width=.45pt] ",
              paste(c(point(x,y+.105),point(x+.105,y),point(x,y-.105),point(x-.105,y)),collapse=" -- ")," -- cycle;")
}
append_line("\\node[rotate=90] at (0.14,4.86) {Empirical coverage (\\%)};")
append_line("\\node at (7.30,-0.44) {First-stage significance level (\\%)};")
append_line("\\draw[black!65,densely dashed] (8.15,1.98) -- (8.94,1.98);",
            "\\node[anchor=west] at (9.03,1.98) {Nominal 95\\% coverage};")
append_line("\\draw[tapcurve,line width=.85pt] (8.15,1.51) -- (8.94,1.51);",
            "\\fill[tapcurve] (8.545,1.51) circle[radius=1.45pt];",
            "\\node[anchor=west] at (9.03,1.51) {TAP on the same 1,000 trials};")
append_line("\\fill[tapmark] (8.545,1.145) -- (8.65,1.04) -- (8.545,.935) -- (8.44,1.04) -- cycle;",
            "\\node[anchor=west] at (9.03,1.04) {50\\% level used in Table 1};")
append_line("\\end{tikzpicture}")
writeLines(plot, "tap_screen_plot.tex")
writeLines(c("\\documentclass[border=3pt]{standalone}", "\\usepackage{newtxtext,newtxmath,tikz}",
             "\\begin{document}",plot,"\\end{document}"),"tap_screen_coverage.tex")
if (nzchar(Sys.which("pdflatex"))) {
  status <- system2("pdflatex", c("-interaction=batchmode","-halt-on-error","tap_screen_coverage.tex"))
  stopifnot(status == 0L)
}
