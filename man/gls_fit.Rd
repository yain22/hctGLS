\name{gls_fit}
\alias{gls_fit}
\title{Estimate a trial contrast from joint summary moments}
\description{Fits a linear or adaptive borrowing rule to a stack having mean
\eqn{H\theta+b\delta}, with target \eqn{f^T\theta} and scalar external gap \eqn{\delta}.}
\usage{
gls_fit(z, H = NULL, V = NULL, f = NULL, b = NULL,
        method = c("full", "trial", "fixed", "reml", "threshold_reml",
                   "l1", "l1_eb", "clip_gap"), B = 0, cutoff = 1.345)
}
\arguments{
\item{z}{A list returned by \code{trial_moments}, or a finite vector of observed moments. When using a list, supply the design and covariance inside the list. Supplied moment labels on \code{z}, rows of \code{H}, axes of \code{V} and entries of \code{b} must agree in order. Supplied parameter labels on columns of \code{H} and entries of \code{f} must also agree. Unlabelled coordinates use positional order.}
\item{H}{Mean design with one row per moment. For \code{"trial"}, redundant columns are permitted if the requested contrast is estimable with a free discrepancy. Other methods require full column rank.}
\item{V}{Full joint sampling covariance of the moments. Positive definiteness is required for full, fixed and adaptive fits. With a single external coordinate, trial-only fitting requires only a positive-definite trial block.}
\item{f}{Nonzero vector specifying the contrast of model parameters.}
\item{b}{Direction of a unit external discrepancy. The vector-input default selects the final coordinate.}
\item{method}{\code{"full"} imposes zero gap. \code{"trial"} allows the discrepancy to vary freely, or fits the trial stack alone when no external release is supplied. \code{"fixed"} minimizes worst-case mean square error among calibrated linear fits for the supplied bound. \code{"reml"} and \code{"threshold_reml"} use a working Gaussian discrepancy variance. \code{"l1"} clips the retained standardized contribution at \code{cutoff}; \code{"l1_eb"} selects the Laplace rate by marginal likelihood. \code{"clip_gap"} clips the fitted trial discrepancy to the prespecified bound.}
\item{B}{Nonnegative point-fitting allowance in outcome units for \code{"fixed"} or \code{"clip_gap"}. For other methods leave this argument zero. The protection bound for a fixed interval is passed separately to \code{fixed_interval}.}
\item{cutoff}{Nonnegative dimensionless cutoff for \code{"l1"}. Values 1.345 and 1.96 reproduce the two fixed absolute-penalty rules.}
}
\details{For fixed weights \eqn{w}, require \eqn{H^T w=f}. The fixed-bound rule minimizes \eqn{w^T (V+B^2bb^T)w}. Its sampling variance is \eqn{w^TVw}. Residualizing the discrepancy with respect to the fitted mean design gives its estimate \eqn{D_*}, standard error \eqn{s_*} and standardized value \eqn{T=D_*/s_*}. Adaptive rules require the direction \eqn{b} to be identifiable separately from the columns of \eqn{H}. With \code{"clip_gap"}, observed discrepancies inside the bound give the trial-only estimate. Outside the bound the observed excess contributes to borrowing.

The trial application has \eqn{b} selecting the external entry. With an arbitrary direction, \code{"trial"} denotes the contrast in the augmented design with a freely fitted coefficient for \eqn{b}. A trial contrast can remain estimable when the gap itself is unidentified if it is invariant to that gap. The fixed-bound fit always uses the specified bound. If the floating-point covariance or design is poorly conditioned, \pkg{gmp} evaluates the GLS equations on the exact rational values of the supplied numbers, then converts the estimates and standard errors to numeric results. An estimated covariance gives a feasible rather than known-covariance fit.}
\value{A list of class \code{hct_gls}. \code{estimate} is the fitted contrast. \code{weights}, \code{se} and \code{external_coefficient} are available for fixed linear rules. \code{D}, \code{gap_se} and \code{T} summarize an identifiable discrepancy. \code{trial_estimate}, \code{full_estimate}, \code{full_se} and \code{full_external_coefficient} describe the reference fits when defined. \code{retained} is the adaptive standardized contribution \eqn{\psi(T)}. Undefined diagnostics are \code{NA} or \code{NULL}.}
\examples{
z <- c(7, 5, 6)
H <- rbind(c(1, 0), c(0, 1), c(0, 1))
fit <- gls_fit(z, H, diag(c(.04, .04, .01)), c(1, -1),
               method = "fixed", B = .5)
fit$estimate
}
\seealso{\code{\link{fixed_interval}}, \code{\link{test_and_pool}}, \code{\link{trial_moments}}}
