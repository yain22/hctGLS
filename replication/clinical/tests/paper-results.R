# Check Table S5 column order, interval precision, and both forest plots.
folder <- file.path("replication", "clinical")
out <- tempfile("paper-results-")
status <- system2(file.path(R.home("bin"), "Rscript"),
                  shQuote(c("--vanilla", file.path(folder, "paper_results.R"), out)))
stopifnot(status == 0L)
read <- function(dir, name) read.csv(file.path(dir, name), check.names = FALSE, colClasses = "character")
trial <- read(file.path(folder, "reference"), "trial_estimates.csv")
published <- read(file.path(folder, "reference"), "published_trials.csv")
table <- read(out, "table_s5.csv")
main <- read(out, "figure_2.csv")
supp <- read(out, "figure_s11.csv")
stopifnot(nrow(trial) == 9L, nrow(published) == 3L, nrow(main) == 8L, nrow(supp) == 12L,
          identical(names(table)[-1L], head(supp$label, 9L)),
          identical(unlist(table[1L, -1L], use.names = FALSE), trial$estimate),
          identical(unlist(table[2L, -1L], use.names = FALSE),
                    sprintf("(%s, %s)", trial$lower, trial$upper)),
          identical(main$label, supp$label[c(1L, 6:12)]),
          identical(tail(main$label, 3L), published$study))
for (value in c("estimate", "lower", "upper"))
  stopifnot(identical(supp[[value]], c(trial[[value]], published[[value]])),
            identical(main[[value]], supp[[value]][c(1L, 6:12)]))
