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
supp <- read(out, "figure_s12.csv")
stopifnot(identical(supp, read(out, "figure_s11.csv")))
stopifnot(nrow(trial) == 11L, nrow(published) == 3L, nrow(main) == 10L, nrow(supp) == 14L,
          identical(names(table)[-1L], head(supp$label, 11L)),
          identical(head(supp$label, 2L), c("ANOVA", "ANCOVA")),
          identical(supp$group, c(rep("RCT-only", 2), rep("External-control comparators", 4),
                                  rep("Design-weighted Borrowing GLS", 5), rep("Published randomized trials", 3))),
          identical(supp$label[10:11], c("RCT-only GLS (B -> infinity)", "TAP")),
          identical(unlist(table[1L, -1L], use.names = FALSE), trial$estimate),
          identical(unlist(table[2L, -1L], use.names = FALSE),
                    sprintf("(%s, %s)", trial$lower, trial$upper)),
          identical(main$label, supp$label[c(1:2, 7:14)]),
          identical(tail(main$label, 3L), published$study))
for (value in c("estimate", "lower", "upper"))
  stopifnot(identical(supp[[value]], c(trial[[value]], published[[value]])),
            identical(main[[value]], supp[[value]][c(1:2, 7:14)]))
tap <- read.csv(file.path(out, "tap_details.csv"))
moments <- read.csv(file.path(folder, "reference", "design_moments.csv"))
# Independent transcription of the six GLS fits in Table S5. These check
# the aggregate replay even when the CSV and covariance inputs change together.
stopifnot(identical(c(supp$lower[3], supp$upper[3]), c("-0.362", "-0.168")),
          identical(supp$lower[7:11], c("-0.362", "-0.332", "-0.330", "-0.330", "-0.331")),
          identical(supp$upper[7:11], c("-0.168", "-0.124", "-0.123", "-0.122", "-0.121")),
          abs(moments$sampling_se - .053058978) < 1e-9,
          abs(moments$gap_se - .057631701) < 1e-9,
          abs(moments$covariance - .001132106) < 1e-9)
stopifnot(identical(tail(names(table), 1L), "TAP"), !tap$pooled, tap$level == .95,
          tap$test_level == .50, abs(tap$T - moments$gap / moments$gap_se) < 1e-12,
          abs(tap$p_value - 2 * pnorm(-abs(tap$T))) < 1e-12,
          abs(tap$estimate - moments$estimate) < 1e-12,
          abs(tap$trial_se - moments$sampling_se) < 1e-12,
          abs(tap$full_se^2 - moments$sampling_se^2 +
              (moments$covariance / moments$gap_se)^2) < 1e-12,
          abs(tap$halfwidth - tap$full_se * tap$critical) < 1e-12)
