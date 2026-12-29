\name{HRAlpha-package}
\alias{HRAlpha-package}
\alias{HRAlpha}
\docType{package}
\title{Robust Random Projection Tests for Alpha in Factor Models}
\description{
Tools for the joint null that all intercepts in a linear factor model are zero.
Rows are dates and columns are assets or factors. Factor inputs exclude the
constant. The package uses only the standard R distribution.
}
\details{
Start with \code{\link{hr_test}} for a new panel and
\code{\link{compare_tests}} to compare all four tests. Use
\code{\link{hr_reference}} for repeated tests with a common calibration.
\code{\link{alpha_data}} reads the 75 portfolios, \code{\link{refit_empirical}}
re-estimates the full sample and \code{\link{rolling_alpha}} fits moving windows.
For simulations see \code{\link{simulate_study}} and
\code{\link{alpha_are}}. For the numerical design in the manuscript
see \code{\link{paper_results}}, \code{\link{simulation_draws}} and
\code{\link{reproduce_paper}}.
}
\author{Long Feng, Nankai University.
\email{flnankai@nankai.edu.cn}}
\references{Feng, L. (2026). A Robust Random Projection Test for Alpha under
Strong Dependence and Heavy Tails. Manuscript.}
\examples{
p <- paper_results()
stopifnot(all(p$checks$passed))
p$rolling
}
