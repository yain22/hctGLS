\name{rct_gls_jackknife}
\alias{rct_gls_jackknife}
\title{RCT-only GLS contrast with a within-arm jackknife interval}
\description{Fits the covariate-adjusted trial-only GLS contrast and estimates its
sampling variance by deleting one randomized participant at a time within each arm.
This is the standalone trial interval reported in Tables 1, S3 and S5
and Figures 2, S6 and S12.}
\usage{
rct_gls_jackknife(y, a, h = NULL, level = .95)
}
\arguments{
\item{y}{Numeric vector of trial outcomes.}
\item{a}{Trial assignments, one for treated and zero for concurrent control.}
\item{h}{Optional numeric matrix of baseline terms, without an intercept. Each row
corresponds to one participant. A numeric vector supplies a single term.}
\item{level}{Two-sided confidence level.}
}
\details{Within each arm, the calculation refits the trial GLS baseline adjustment
for each deletion and centres the resulting estimates at their arm-specific average.
For an arm of size \eqn{n_g}, its contribution is \eqn{(n_g-1)/n_g} times the sum
of the squared centred estimates. The standard error is the square root of the sum
of the arm contributions. The interval uses the normal quantile at the requested level.
Use independent entrants and fixed arm sizes, with at least two participants in
each arm and an invertible baseline covariance in every deletion.
The first-order joint variance is also returned for comparison with the trial-only
fit from \code{gls_fit}. Fixed-bound and test-and-pool GLS use the original joint
covariance of the trial and external summaries.}
\value{A named numeric vector with the full-data \code{estimate}, jackknife
\code{se}, interval endpoints \code{lower} and \code{upper}, \code{halfwidth}
and first-order \code{joint_variance}.}
\seealso{\code{\link{trial_moments}}, \code{\link{gls_fit}}, \code{\link{test_and_pool}}}
\examples{
a <- rep(c(1, 0), c(6, 4))
x <- c(2, 5, 1, 6, 3, 4, 3, 4, 1, 5)
y <- c(4, 7, 3, 8, 5, 4, 2, 4, 1, 6)
rct_gls_jackknife(y, a, x)
}
