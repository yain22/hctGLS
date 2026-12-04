# Load the package comparator implementations from this checkout for standalone refits.
local({
  loader <- Find(function(f) !is.null(f$chdir) && (is.character(f$ofile) || is.character(f$file)),
                 rev(sys.frames()))
  path <- if (is.null(loader)) sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
          else if (is.character(loader$ofile)) loader$ofile else loader$file
  directory <- if (isTRUE(loader$chdir)) "." else dirname(path)
  package_r <- file.path(directory, "..", "..", "..", "R")
  rm(loader, path, directory)
  for (file in c("gao_engine.R", "comparators.R"))
    sys.source(file.path(package_r, file), envir = environment())
  methods <- c("gao_treatment", "gao_load_official", "gao_official", "gao_adaptive_fit",
               "gao_paper_acw", "li_aipw")
  list2env(mget(methods, envir = environment()), envir = parent.env(environment()))
})
