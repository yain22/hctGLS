# Adapter to the authors' SelectiveIntegrative v0.5 implementation in inst/vendor.
gao_treatment <- function(arm) {
  if (is.factor(arm)) arm <- as.character(arm)
  if (!(is.numeric(arm) || is.character(arm) || is.logical(arm)) ||
      !is.null(dim(arm)) || !all(arm %in% 0:1) || !all(0:1 %in% arm)) {
    stop("Trial treatment must contain both 0 and 1, with no other or missing values.")
  }
  as.integer(arm)
}

gao_load_official <- function(directory = system.file("vendor", "SelectiveIntegrative",
                                                      package = "hctGLS", mustWork = TRUE)) {
  packages <- c("caret", "glmnet", "MASS", "nleqslv")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("The Gao adaptive lasso requires the R packages: ", paste(missing, collapse = ", "))
  }
  if (utils::packageVersion("glmnet") < "4.1-4") stop("The Gao adaptive lasso requires glmnet >= 4.1-4.")
  files <- c("cvLasso.R", "stopTests.R", "dataInput.R", "dataToy.R",
             "utils_ACW.R", "estimateAIPW.R", "estimateEC.R", "estimateACW.R",
             "estimateACWLASSO.R", "estimateFinal.R", "estimateLASSO.R",
             "fitModels.R", "s3_methods.R", "srEC.R")
  upstream <- new.env(parent = asNamespace("stats"))
  for (f in files) sys.source(file.path(directory, "R", f), envir = upstream)
  upstream
}

gao_run_official <- function(trial, external, basis, e, official) {
  trial <- trial[c("Y", "A", basis)]
  external <- external[c("Y", basis)]
  trial$A <- gao_treatment(trial$A)
  external$A <- 0L
  formula <- Y ~ A
  if (length(basis)) {
    # The upstream formula parser expects syntactic baseline names.
    terms <- paste0("x", seq_along(basis))
    names(trial)[match(basis, names(trial))] <- terms
    names(external)[match(basis, names(external))] <- terms
    formula <- stats::as.formula(paste("Y ~ A * (", paste(terms, collapse = " + "), ")"))
  }
  dr <- official$dataInput(trial, formula, A ~ 1)
  de <- official$dataInput(external, formula, A ~ 1)
  warnings <- character()
  result <- withCallingHandlers(
    official$srEC(dr, de, ps.rct = rep(e, nrow(trial)), method = "glm",
                  rct.trControl = caret::trainControl(method = "none"),
                  ec.trControl = caret::trainControl(method = "none"),
                  nu.vector = c(1, 2), min.lambda = NULL),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  selected <- result[["subset.idx"]]
  if (!is.numeric(selected) || any(!is.finite(selected)) ||
      any(selected != trunc(selected) | selected < 1 | selected > nrow(external)) ||
      anyDuplicated(selected)) stop("Invalid external row indices from SelectiveIntegrative.")
  if (!length(selected)) {
    # Version 0.5 returns the two baseline fits when the selected set is empty.
    result$acw.lasso <- result$aipw
    result$acw.final <- result$aipw
  }
  result$warnings <- unique(warnings)
  result
}

gao_official <- function(rct, external, official, basis = "X", e = 0.5) {
  result <- gao_run_official(rct, external, basis, e, official)
  retained <- length(result$subset.idx) / nrow(external)
  methods <- c("aipw", "acw", "acw.lasso", "acw.final")
  out <- do.call(rbind, lapply(methods, function(name) {
    fit <- result[[name]]
    data.frame(method = paste0("Gao_official_", name), estimate = as.numeric(fit$tau.hat),
               se = as.numeric(fit$sd.hat), retained = retained)
  }))
  attr(out, "warnings") <- result$warnings
  out
}

gao_adaptive_fit <- function(trial, external, basis, e, official = NULL) {
  if (is.null(official)) official <- gao_load_official()
  result <- gao_run_official(trial, external, basis, e, official)
  estimate <- result[["acw.lasso"]][["tau.hat"]]
  se <- result[["acw.lasso"]][["sd.hat"]]
  if (!is.numeric(estimate) || length(estimate) != 1L || !is.finite(estimate) ||
      !is.numeric(se) || length(se) != 1L || !is.finite(se) || se < 0) {
    stop("SelectiveIntegrative returned an invalid adaptive-lasso estimate or standard error.")
  }
  list(estimate = as.numeric(estimate), se = as.numeric(se),
       selected = as.integer(result$subset.idx), warnings = result$warnings)
}
