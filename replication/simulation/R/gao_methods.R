# Gao et al. comparators. All input paths are relative to the project.
# Official-code output is kept separate from the paper's baseline Eq. (1).

gao_treatment <- function(arm) {
  if (is.factor(arm)) arm <- as.character(arm)
  if (!(is.numeric(arm) || is.character(arm) || is.logical(arm)) ||
      !is.null(dim(arm)) || !all(arm %in% 0:1) || !all(0:1 %in% arm)) {
    stop("Trial treatment must contain both 0 and 1, with no other or missing values.")
  }
  as.integer(arm)
}

gao_load_official <- function(directory) {
  env <- new.env(parent = globalenv())
  files <- c("cvLasso.R", "stopTests.R", "dataInput.R", "dataToy.R",
             "utils_ACW.R", "estimateAIPW.R", "estimateEC.R", "estimateACW.R",
             "estimateACWLASSO.R", "estimateFinal.R", "estimateLASSO.R",
             "fitModels.R", "s3_methods.R", "srEC.R")
  for (f in files) sys.source(file.path(directory, "R", f), envir = env)
  env
}

gao_official <- function(rct, external, official, basis = "X", e = 0.5) {
  # Required columns: rct has Y,A and each basis column; external has Y and basis.
  # Treatment-by-basis terms allow separate regression coefficients in both arms.
  rct$A <- gao_treatment(rct$A)
  external$A <- 0
  formula <- as.formula(paste("Y ~ A * (", paste(basis, collapse = " + "), ")"))
  dr <- official$dataInput(rct, formula, A ~ 1)
  de <- official$dataInput(external, formula, A ~ 1)
  warnings <- character()
  result <- withCallingHandlers(
    official$srEC(dr, de, ps.rct = rep(e, nrow(rct)), method = "glm",
                  rct.trControl = caret::trainControl(method = "none"),
                  ec.trControl = caret::trainControl(method = "none"),
                  nu.vector = c(1, 2), min.lambda = NULL),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  retained <- length(result$subset.idx) / nrow(external)
  # No retained controls: the official implementation returns only AIPW and ACW.
  for (name in c("acw.lasso", "acw.final"))
    if (is.null(result[[name]])) result[[name]] <- result$aipw
  out <- do.call(rbind, lapply(c("aipw", "acw", "acw.lasso", "acw.final"), function(name) {
    data.frame(method = paste0("Gao_official_", name),
               estimate = as.numeric(result[[name]]$tau.hat),
               se = as.numeric(result[[name]]$sd.hat), retained = retained)
  }))
  attr(out, "warnings") <- unique(warnings)
  out
}

gao_paper_acw <- function(rct, external, basis = "X", e = 0.5) {
  # Literal baseline Eq. (1); linear outcome models, entropy balancing, and
  # the constant variance-ratio estimate in Remark 1 of the article.
  Zr <- cbind(1, as.matrix(rct[, basis, drop = FALSE]))
  Ze <- cbind(1, as.matrix(external[, basis, drop = FALSE]))
  A <- gao_treatment(rct$A)
  Y <- rct$Y
  ye <- external$Y
  n <- nrow(Zr)
  fit0 <- lm.fit(Zr[A == 0, , drop = FALSE], Y[A == 0])
  fit1 <- lm.fit(Zr[A == 1, , drop = FALSE], Y[A == 1])
  m0r <- drop(Zr %*% fit0$coefficients)
  m1r <- drop(Zr %*% fit1$coefficients)
  m0e <- drop(Ze %*% fit0$coefficients)
  cal <- nleqslv::nleqslv(
    rep(0, ncol(Ze)),
    fn = function(a) drop(crossprod(Ze, exp(drop(Ze %*% a)))) - colSums(Zr),
    jac = function(a) crossprod(Ze, Ze * exp(drop(Ze %*% a))),
    method = "Newton", control = list(maxit = 500, ftol = 1e-10))
  if (cal$termcd > 2 || max(abs(cal$fvec)) > 1e-6)
    stop("Paper ACW entropy calibration failed")
  qr <- exp(drop(Zr %*% cal$x))
  qe <- exp(drop(Ze %*% cal$x))
  rr <- mean((Y[A == 0] - m0r[A == 0])^2) / mean((ye - m0e)^2)
  trial <- m1r - m0r + A * (Y - m1r) / e -
    (1 - A) * qr * (Y - m0r) / (qr * (1 - e) + rr)
  ext <- -rr * qe * (ye - m0e) / (qe * (1 - e) + rr)
  est <- (sum(trial) + sum(ext)) / n
  # Fixed source sizes: center within each source, rather than using a random-
  # mixture variance. This is the plug-in IF variance under compatibility.
  se <- sqrt(sum((trial - mean(trial))^2) + sum((ext - mean(ext))^2)) / n
  data.frame(method = "Gao_paper_ACW", estimate = est, se = se,
             retained = 1, variance_ratio = rr,
             calibration_error = max(abs(cal$fvec)))
}
