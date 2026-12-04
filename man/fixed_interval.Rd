\name{fixed_interval}
\alias{fixed_interval}
\title{Calibrate a fixed linear interval for bounded external discrepancy}
\description{Computes the shortest centred symmetric interval for a specified linear fit, fixed sampling covariance, and a prespecified bound on the true discrepancy in the Gaussian summary experiment.}
\usage{
fixed_interval(fit, B = fit$B, level = 0.95)
}
\arguments{
\item{fit}{A \code{gls_fit} result for a fixed linear rule (\code{"full"}, \code{"trial"} or \code{"fixed"}) with positive sampling standard error.}
\item{B}{Nonnegative protection bound on the actual gap in outcome units. It may differ from the point-fitting allowance.}
\item{level}{Target two-sided coverage probability, strictly between zero and one.}
}
\details{With weight vector \eqn{w}, write \eqn{s^2=w^TVw} and \eqn{u=B|w^Tb|/s}. The half-width is \eqn{s} times the specified quantile of \eqn{|N(u,1)|}. The worst signed shifts are attained at the boundary for a fixed rule. An estimated covariance produces a plug-in interval; the finite-sample guarantee assumes the Gaussian model and known covariance. This calculation does not calibrate intervals for adaptive rules.}
\value{A named numeric vector with \code{estimate}, \code{lower}, \code{upper}, \code{se}, \code{critical}, \code{max_bias} and \code{halfwidth}.}
\examples{
stack <- trial_moments(c(2, 4, 3, 6, 4, 8), c(0, 0, 0, 1, 1, 1),
                       external = external_regression(c(1, 2, 3, 5)))
fixed_interval(gls_fit(stack, method = "fixed", B = .5))
}
\seealso{\code{\link{gls_fit}}}
