\name{trial_moments}
\alias{trial_moments}
\title{Stack randomized trial moments and a transported control prediction}
\description{Standardizes an external regression to all trial covariates and propagates its covariance jointly with the randomized-arm summaries.}
\usage{
trial_moments(y, a, h = NULL, external = NULL, trial_cov = NULL,
              cross_cov = NULL, arm_divisor = c("empirical", "unbiased"))
}
\arguments{
\item{y}{Finite numeric vector of observed trial outcomes.}
\item{a}{Treatment assignments, 1 for treatment and 0 for concurrent control.}
\item{h}{Numeric baseline basis excluding the intercept. Specify the same basis, coding and column order as in the external regression.}
\item{external}{An \code{external_regression} result or a list with numeric coefficient vector \code{gamma} (intercept first) and its full sampling covariance matrix \code{Vgamma}. A supplied \code{basis} must match the columns of \code{h}. Available coefficient names and covariance axis names must agree with one another and with a named trial basis, in order. The first coefficient may be labelled \code{"(Intercept)"}, \code{"intercept"}, \code{"1"}, or left blank. Unnamed vectors and matrix axes use positional order. Use \code{NULL} for trial-only moments.}
\item{trial_cov}{Optional covariance of the trial vector \eqn{W}, in the order stated below. The supplied covariance must describe the arm means actually computed. Named axes must match the trial moment labels returned by a trial-only call, such as \code{"T.age"}, \code{"T.Y"}, \code{"C.age"}, \code{"C.Y"} for a single term named \code{age}.}
\item{cross_cov}{Optional matrix \eqn{\operatorname{cov}(W,\widehat\gamma_E)}, with rows ordered as \eqn{W} and columns ordered as \code{gamma}. Available row and column labels are checked in those orders. The default sets this cross-source covariance to zero.}
\item{arm_divisor}{When estimating arm covariance from the records, divide the within-arm centred cross-product by \eqn{n_g^2} (\code{"empirical"}, as in the simulation) or \eqn{n_g(n_g-1)} (\code{"unbiased"}).}
}
\details{In order, \eqn{W} contains the treated covariate means, treated outcome mean, concurrent-control covariate means, and concurrent-control outcome mean. The external coordinate is the average of the fitted control predictions over both randomized arms. Even independent sources give nonzero covariances between this prediction and the trial summaries when shared covariates are prognostic.
The default trial covariance treats the two arms as independent samples conditional on their sizes, as in a superpopulation analysis with independent entrants and complete randomization. Raw arm means target the same trial population under constant treatment allocation. If allocation probabilities vary across strata, first standardize both arms to the target stratum distribution and supply those moments, their mean design and their joint covariance directly to \code{gls_fit}. At least two observations per arm are needed to estimate the covariance here. The reported stack covariance is a first-order linearization. Common frames, overlapping individuals or correlated recruitment may require a supplied \code{cross_cov}.}
\value{A list with numeric moment vector \code{Z}, design matrix \code{H}, sampling covariance \code{V}, treatment contrast \code{f}, and external discrepancy direction \code{b}. The last coordinate is external when a release is included. At a large common measurement level, \code{Z} can carry an attribute preserving differences smaller than the spacing of the displayed arm means. For a nearly singular stack, \code{V} can carry the unrounded covariance to preserve small components of sampling variance. Passing the returned stack to \code{gls_fit}, or saving it using \code{saveRDS}, retains this information.}
\examples{
ext <- external_regression(c(1, 2, 3, 5))
stack <- trial_moments(c(2, 4, 3, 6, 4, 8), c(0, 0, 0, 1, 1, 1),
                       external = ext)
stack$Z
}
\seealso{\code{\link{external_regression}}, \code{\link{gls_fit}}}
