# Refit the paper's AIPW comparator on the recruitment simulation terms.
fit_aipwr <- local({
  # source() and sys.source() keep the input filename in different frame fields.
  loader <- Find(function(f) !is.null(f$chdir) && (is.character(f$ofile) || is.character(f$file)),
                 rev(sys.frames()))
  path <- if (is.null(loader)) sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
          else if (is.character(loader$ofile)) loader$ofile else loader$file
  directory <- if (isTRUE(loader$chdir)) "." else dirname(path)
  sys.source(file.path(directory, "..", "..", "..", "R", "comparators.R"), envir = environment())
  rm(loader, path, directory)

  function(trial, external, degree = 1L) {
    basis <- "X"
    if (degree != 1L) {
      trial$X2 <- trial$X^2
      external$X2 <- external$X^2
      basis <- c("X", "X2")
    }
    fit <- li_aipw(trial, external, basis, e = mean(trial$A))
    if (fit[["se"]] <= 0) stop("The AIPW interval requires a positive standard error")
    fit
  }
})
