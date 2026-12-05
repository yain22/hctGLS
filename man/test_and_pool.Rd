\name{test_and_pool}
\alias{test_and_pool}
\alias{tap_variance}
\title{Test the adjusted external discrepancy and select the GLS fit}
\description{Selects full design-weighted or RCT-only generalized least squares
and computes the selection-adjusted confidence interval of Supplementary Algorithm S2.}
\usage{
test_and_pool(moments, test_level = 0.50, level = 0.95, diagnostic = FALSE)

tap_variance(fit, delta = 0)
}
\arguments{
\item{moments}{A list from \code{trial_moments} with an external regression
summary, or a list with the same \code{Z}, \code{H}, \code{V}, \code{f} and
discrepancy direction \code{b} used by \code{gls_fit}. The gap must be identifiable.}
\item{test_level}{Significance level for the two-sided first-stage test of zero adjusted control gap.
The simulations use 0.20, which pools when the absolute standardized gap is at most 1.28155.
The clinical analysis uses the package default of 0.50, with cutoff 0.67449.}
\item{level}{Confidence level for the treatment-contrast interval.}
\item{diagnostic}{If true, also return the ordinary interval from the selected
fit. This optional interval treats the branch as fixed.}
\item{fit}{The result of \code{test_and_pool}.}
\item{delta}{One or more specified true external prediction discrepancies in
outcome units. The default zero evaluates the sampling variance under the null.}
}
\details{Write \eqn{T=D_*/s_*} for the standardized external-minus-concurrent
control gap after adjustment for baseline imbalance. Full borrowing is selected
when \eqn{|T|} is at most the two-sided normal cutoff, and RCT-only GLS
otherwise. The test uses the prespecified external design weights.

The primary interval is centred at the selected estimate and has half-width
\eqn{h\sigma_0}, where \eqn{\sigma_0} is the full-borrowing standard error.
With known sampling covariance in the Gaussian model, the error of full GLS
around its own mean is independent of \eqn{T}. Conditional on that test statistic,
the standardized estimation error has unit variance and a branch-specific mean.
The calibration averages these conditional normal probabilities and protects
the target coverage over every true standardized gap. Numerical calibration
rounds the ratio of the standard error of the full-minus-trial adjustment to
\eqn{\sigma_0} upwards in increments of 0.00025 and checks coverage on a
grid with integration, interpolation and normal-tail error bounds.

An analytic alternative adds the largest possible absolute shift of the
selected centre from the RCT-only estimate to the ordinary RCT-only half-width.
This envelope also applies to extreme ratios or requested probability levels.
With an estimated sampling covariance these are Gaussian plug-in intervals.

\code{tap_variance} computes the point estimator's sampling variance at a
specified true gap. Let \eqn{t=\delta/s_*}, \eqn{k} be the test cutoff, and
\eqn{W=T\,1\{|T|>k\}} for \eqn{T\sim N(t,1)}. The difference from full
borrowing on rejection is proportional to \eqn{W}. Since full GLS is
independent of \eqn{T} in the Gaussian model, the variance is
\eqn{\sigma_0^2+\sigma_{\rm adj}^2\operatorname{var}_t(W)}, where
\eqn{\sigma_{\rm adj}=|a_0|s_*} is the standard deviation of the adjustment from
RCT-only to full borrowing. Write \eqn{a=-k-t}, \eqn{b=k-t} and
\eqn{p=\Phi(b)-\Phi(a)}. The first two moments about \eqn{t} are
\deqn{E_t(W-t)=\phi(b)-\phi(a)-tp,}
\deqn{E_t\{(W-t)^2\}=1-p+b\phi(b)-a\phi(a)+t^2p.}
Subtract the square of the first moment from the second to obtain the variance.
As the absolute true gap increases, the test almost always rejects and the
variance approaches the RCT-only variance. A normal interval based solely on
this variance would ignore the adaptive estimator's bias and nonnormal shape.
}
\value{A list with \code{estimate}, \code{lower}, \code{upper}, \code{halfwidth}
and \code{critical} (the half-width in full-borrowing standard errors).
\code{pooled} gives the branch decision. \code{D}, \code{gap_se}, \code{T} and
\code{p_value} give the adjusted discrepancy, its standard error, test statistic
and two-sided p-value. The reference fits have \code{full_estimate},
\code{trial_estimate}, \code{full_se} and \code{trial_se}. \code{adjustment_se}
is the standard deviation of the full-minus-trial adjustment, and
\code{test_level} and \code{level} are the requested probability levels. If requested,
\code{selected_interval} gives the two diagnostic endpoints. \code{tap_variance}
returns one variance in squared outcome units per supplied \code{delta}.}
\examples{
release <- external_regression(c(1, 2, 3, 5))
stack <- trial_moments(c(2, 4, 3, 6, 4, 8), c(0, 0, 0, 1, 1, 1),
                       external = release)
fit <- test_and_pool(stack)
unlist(fit[c("pooled", "p_value", "estimate", "lower", "upper")])
sqrt(tap_variance(fit, delta = c(0, .25, .50)))
}
\seealso{\code{\link{gls_fit}}, \code{\link{trial_moments}}, \code{\link{fixed_interval}}}
