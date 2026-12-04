# The trial randomized 232 patients to CGM and 219 to the concurrent control.
randomized_trial_frame <- function(cohort) {
  patients <- cohort[["trial_all"]]
  if (is.null(patients)) {
    retained <- cohort[["trial"]]
    excluded <- cohort[["trial_excluded"]]
    if (is.null(retained) || is.null(excluded))
      stop("Randomized denominators require trial_all or both trial and trial_excluded.")
    if (!isTRUE(all(retained$model_complete)) || !isTRUE(all(!excluded$model_complete)))
      stop("The complete and excluded trial records have inconsistent completion indicators.")
    patients <- rbind(retained, excluded)
  }
  if (!all(c("id", "A", "model_complete") %in% names(patients)) ||
      anyNA(patients$id) || any(!nzchar(as.character(patients$id))) || anyDuplicated(patients$id))
    stop("Each randomized patient must have a unique identifier.")
  if (anyNA(patients$model_complete) || !all(patients$A %in% 0:1) ||
      sum(patients$A == 1L) != 232L || sum(patients$A == 0L) != 219L)
    stop("The randomized frame must include all 232 CGM and 219 concurrent-control patients.")
  patients
}
