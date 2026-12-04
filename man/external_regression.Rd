\name{external_regression}
\alias{external_regression}
\title{Release a control regression and its joint coefficient covariance}
\description{Fits a linear regression with an intercept to external control outcomes.
Known inclusion probabilities recover the reference regression under suitable sampling and moment conditions.}
\usage{
external_regression(y, h = NULL, inclusion_prob = NULL,
                    variance = c("sandwich", "finite_frame"))
}
\arguments{
\item{y}{Finite numeric vector of observed control outcomes.}
\item{h}{Numeric vector or matrix of prespecified baseline functions, excluding the intercept. Use the same columns in the trial. The default fits an intercept.}
\item{inclusion_prob}{One known probability in (0, 1] for each observed external record. The default gives each record unit weight.}
\item{variance}{\code{"sandwich"} gives the independent-record covariance of the regression coefficients. \code{"finite_frame"} conditions on a fixed finite frame and requires actual independent Poisson inclusion probabilities.}
}
\details{With an intercept prepended to the basis, let \eqn{z_j} denote its column vector,
\eqn{w_j=1/\pi_j}, \eqn{G=\sum_j w_j z_j z_j^T} and \eqn{e_j} the fitted residual.
The release has covariance
\deqn{G^{-1}\left(\sum_j w_j^2 e_j^2 z_jz_j^T\right)G^{-1}.}
The finite-frame option multiplies each score outer product by \eqn{1-\pi_j}.
The weighted fit scales each design column internally and returns coefficients
and covariances in the supplied units. If a covariate varies only slightly
around a large common offset, centre it at the same reference value in both
sources before fitting.
The covariance with squared weights is first order for the reference-law projection under the independent sampling model. Finiteness of the limiting weighted score variance and regularity of the weighted design are required. For a complex survey, correlated records, or probabilities estimated using the same observations, construct the appropriate joint coefficient covariance externally and pass it to \code{trial_moments}.}
\value{A list with \code{gamma} (intercept followed by slopes), \code{Vgamma} (their full covariance), \code{basis} (column names) and \code{variance} (covariance convention).}
\examples{
x <- c(-1, 0, 1, 2, 3)
external_regression(c(1, 2, 4, 4, 6), h = x,
                    inclusion_prob = c(.25, .50, .50, .75, 1))
}
\seealso{\code{\link{trial_moments}}}
