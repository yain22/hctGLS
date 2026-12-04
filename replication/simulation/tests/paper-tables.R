# Run from the repository root after reproduce_tables.R.
# Character comparisons preserve the precision printed in the manuscript.
read_table <- function(directory, table) {
  read.csv(file.path(directory, paste0(table, ".csv")), colClasses = "character",
           check.names = FALSE)
}
actual <- file.path("results", "tables")
published <- file.path("replication", "simulation", "tests", "published")
for (table in c("table_1", "table_s3", "table_s4")) {
  if (!identical(read_table(actual, table), read_table(published, table)))
    stop("Published rows or displayed precision differ in ", table)
}

# Table 1 uses the quadratic fit for setting S2.
main <- read_table(actual, "table_1")
basis <- read_table(actual, "table_s3")
stopifnot(all(main[main$Setting == "S2", -1] == basis[basis$Basis == "Quadratic", -1]))
