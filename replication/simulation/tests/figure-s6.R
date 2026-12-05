# Check the distributed manual against the full-precision Figure S6 results.
results <- read.csv("replication/simulation/reference/method_intervals.csv")
html <- paste(readLines("docs/hctgls-comparators.html", encoding = "UTF-8"), collapse = "\n")
pattern <- '<span class="forest-values">([^<]+)</span>'
matches <- regmatches(html, gregexpr(pattern, html, perl = TRUE))[[1L]]
display <- sub(pattern, "\\1", matches, perl = TRUE)
display <- display[display != "Estimate [95% CI]"]
format_value <- function(x) sub("^-", "\u2212", sprintf("%.3f", x))
expected <- sprintf("%s [%s, %s]", format_value(results$estimate),
                    format_value(results$lower), format_value(results$upper))
stopifnot(nrow(results) == 11L, identical(display, expected),
          grepl("B \u2192 \u221e (RCT-only GLS)", html, fixed = TRUE),
          !grepl("<U\\+[0-9A-F]{4}>", html))
