\name{alpha_are}
\alias{alpha_are}
\title{Relative efficiency of projected HR under block dependence}
\description{
Calculates first-order ratios of the squared signals required by the
three competitors and by HR at common size and power.
}
\usage{
alpha_are(law = c("normal", "t3", "mixture"), gamma = 1/4,
          theta = NULL, B = 1000L, c = 0.5, k = 50L, blocks = 4L,
          rho = 0.6, eta = 0.05, beta = 0.8, mix = 0.3)
}
\arguments{
\item{law}{Gaussian, standardized multivariate Student with three
degrees of freedom, or standardized two-component Gaussian mixture.}
\item{gamma}{Projection-to-asset ratio \eqn{k/N} in \eqn{(0,1]}.}
\item{theta}{Nonnegative factor-design coefficient
\eqn{T\sum h_t^4/(\sum h_t^2)^2-1}, where \eqn{h} is the constant
residualized on the factors. The default uses the population limit for
three independent unit variance Gaussian factors with means 0.15.
Use zero for centered factors.}
\item{B}{Number of projections.}
\item{c}{Projection-to-time ratio \eqn{k/T} in \eqn{(0,1)}.}
\item{k}{Projection dimension for the marginal comparisons.}
\item{blocks}{Fixed number of equal blocks. Use one for compound symmetry.}
\item{rho}{Within-block correlation in \eqn{(0,1)}.}
\item{eta}{Common size between zero and one.}
\item{beta}{Target power strictly between \code{eta} and one.}
\item{mix}{Probability of the high-variance component, with variance ratio 25.
Only used by \code{law = "mixture"}.}
}
\details{
The LFL ratio uses the common projection spaces and limiting overlap in
Section 4.3. The PY and LFM comparisons use the chi-squared limits for
dispersed signals that sum to zero within each equal block. These leading
ratios grow with the square root of the projection dimension. They require
the design and moment conditions of the corresponding theorems.
The calculation assumes calibration at the generating null distribution.
}
\value{
A numeric vector with names \code{LFL}, \code{PY} and \code{LFM}. A value
above one means that the competitor requires more squared signal than HR.
}
\examples{
alpha_are("t3")
alpha_are("mixture", gamma = 1/3, k = 40)
alpha_are("t3", B = 1, theta = 0)["LFL"]
}
\seealso{\code{\link{lfl_test}}, \code{\link{py_test}}, \code{\link{lfm_test}}}
