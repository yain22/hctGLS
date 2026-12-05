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

# Replay both S2 bases on one archived trial. This also checks that X2 is a
# second measured covariate and the additional term is the square of X1.
source("replication/simulation/R/gls_methods.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261119L + 300000L + 1L)
trial <- sample_source(300L, "S2_projection", "trial")
trial$A <- sample(rep(0:1, c(100L, 200L)))
external <- sample_source(1000L, "S2_projection", "external")
archive <- read.csv("replication/simulation/reference/paper_replicates.csv.gz")
stopifnot(identical(study_basis(trial),paste0("X",1:10)),
          identical(study_basis(external,2L),c(paste0("X",1:10),"X1_sq")),
          !isTRUE(all.equal(trial$X2,trial$X1^2)), identical(trial$X1_sq,trial$X1^2))
for (k in 1:2) {
  full <- gls_estimate(moment_stack(trial,external,k))
  saved <- subset(archive, scenario == "S2" & degree == k & rep == 1L & method == "design_gls")
  stopifnot(nrow(saved) == 1L, abs(saved$estimate - full[["estimate"]]) < 1e-10,
            abs(saved$halfwidth - full[["halfwidth"]]) < 1e-10)
}
