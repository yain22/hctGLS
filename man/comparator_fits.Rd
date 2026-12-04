\name{comparator_fits}
\alias{aipw_fit}
\alias{acw_fit}
\alias{adaptive_lasso_fit}
\title{Estimate a randomized trial treatment contrast with external controls}
\description{Fit the AIPW, ACW or adaptive-lasso comparator used in the manuscript.
Each estimates the mean continuous outcome under treatment minus the mean under control
in the trial population, using one randomized trial and one independent external control sample.}
\usage{
aipw_fit(trial, external, covariates, outcome = "Y", treatment = "A",
         treatment_prob = .5)
acw_fit(trial, external, covariates, outcome = "Y", treatment = "A",
        treatment_prob = .5)
adaptive_lasso_fit(trial, external, covariates, outcome = "Y", treatment = "A",
                   treatment_prob = .5)
}
\arguments{
  \item{trial, external}{Data frames with one row per participant and complete data
  for all columns used. Both sources use the same outcome definition, follow-up period
  and covariate coding. All external participants received control.}
  \item{covariates}{Character vector of shared baseline column names.
  Numeric columns enter linearly. Factors and character columns are coded jointly across
  the two sources. To include a nonlinear term, add the transformed column to both data frames.
  Use \code{character(0)} for an intercept-only model.}
  \item{outcome}{Name of the numeric outcome column in both data frames.}
  \item{treatment}{Name of the trial assignment column, coded 1 for treatment and 0 for control.
  If present in the external data, it must be zero throughout.}
  \item{treatment_prob}{Known, constant probability of assignment to treatment in the trial.
  The default of 0.5 specifies equal randomization.}
}
\details{
\code{aipw_fit} implements the estimator of Li et al. (2023, Section 2.4)
with the manuscript's unit working control-variance ratio. A pooled linear
regression estimates the control mean and a separate linear regression estimates the
treated mean. Logistic regression estimates trial membership, with fitted probabilities
bounded to \eqn{[10^{-6},1-10^{-6}]} for the weighting calculation. The standard error
uses the score variance within each of the three observed groups at its observed size.
Li et al. supply their own simulation routines in the article's supporting information.
Those routines estimate the variance ratio and use a stacked estimating-equation sandwich.

\code{acw_fit} implements Gao et al. (2025, equation 1 and Remark 1).
Entropy calibration matches external covariate totals to trial totals. Separate
linear regressions in the trial arms estimate their outcome means. A constant
control-variance ratio is estimated from the concurrent and external residuals.
The standard error centres the scores separately in the trial and external samples.
The full-borrowing interpretations of AIPW and ACW require comparable conditional
control means across sources and adequate covariate overlap.

\code{adaptive_lasso_fit} calls the authors' bundled \emph{SelectiveIntegrative}
version 0.5 code, using its \code{srEC} fit with linear outcome models and tuning
powers 1 and 2. It returns the \code{acw.lasso} estimate and the software standard
error before post-selection matching. When selection is empty, it returns the
upstream trial-only AIPW fit. Its normal interval can undercover after selection.
For very small or large covariate units, centre and rescale the continuous terms
identically in both sources before fitting the adaptive lasso. A failed calibration
raises an error. Other warnings from the upstream fit are available in \code{warnings}.
}
\value{A list containing \code{estimate}, \code{se}, \code{lower} and \code{upper}
(the two-sided 95\% normal interval) and \code{n_external_used}.
AIPW also returns \code{source_p_min}, \code{source_p_max} and \code{clipped_count}.
ACW returns \code{variance_ratio} and \code{calibration_error} (the largest absolute difference
in fitted and target covariate totals, including the intercept). Adaptive lasso returns
\code{selected} (one-based row indices in the supplied external data) and \code{warnings}
(upstream fitting warnings).}
\references{
Li X, Miao W, Lu F and Zhou X-H (2023). Improving efficiency of inference in clinical
trials with external control data. \emph{Biometrics}, 79, 394--403. \doi{10.1111/biom.13583}.

Gao C, Yang S, Shan M, Ye W, Lipkovich I and Faries D (2025).
Improving randomized controlled trial analysis via data-adaptive borrowing.
\emph{Biometrika}, 112, asae069. \doi{10.1093/biomet/asae069}.
The adaptive-lasso source is pinned to the
\href{https://github.com/IntegrativeStats/SelectiveIntegrative/tree/9aa23352402c467892ae8f817630bc98d312603c}{authors' version 0.5}.
}
\examples{
set.seed(17)
trial <- data.frame(x = rnorm(100), A = sample(rep(0:1, each = 50)))
trial$Y <- 0.4 * trial$A + trial$x + rnorm(100)
external <- data.frame(x = rnorm(120))
external$Y <- external$x + rnorm(120)

aipw_fit(trial, external, "x")[c("estimate", "lower", "upper")]
if (requireNamespace("nleqslv", quietly = TRUE))
    acw_fit(trial, external, "x")[c("estimate", "lower", "upper")]
if (all(vapply(c("caret", "glmnet", "MASS", "nleqslv"), requireNamespace,
               logical(1), quietly = TRUE))) {
    fit <- adaptive_lasso_fit(trial, external, "x")
    fit[c("estimate", "lower", "upper", "n_external_used")]
}
}
\seealso{\code{\link{gls_fit}} for Design-weighted Borrowing GLS.}
