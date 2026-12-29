\name{lfl_test}
\alias{lfl_test}
\alias{lfl_reference}
\alias{py_test}
\alias{lfm_test}
\title{Projected least squares and marginal tests for joint pricing errors}
\description{
Test all intercepts jointly using projected least squares (LFL), a
thresholded sum of squared intercept statistics (PY), or a spatial-sign
quadratic with a wild bias correction (LFM).
}
\usage{
lfl_reference(T, N, p, B = 1000L, k = NULL, draws = 1000L,
              seed = NULL, bank = NULL)

lfl_test(Y, F, B = 1000L, k = NULL, reference = NULL,
         draws = 1000L, seed = NULL, bank = NULL)

py_test(Y, F)

lfm_test(Y, F, reps = 100L, seed = NULL, tol = 1e-7,
         maxit = 500L, signs = NULL)
}
\arguments{
\item{Y}{Numeric excess returns, dates in rows and assets in columns.}
\item{F}{Numeric factor matrix, in the same date order as \code{Y},
without a constant. Use \code{NULL} for no factors.}
\item{T, N, p}{Numbers of dates, assets and factors.}
\item{B}{Number of Gaussian portfolio projections. A supplied reference
sets the default for \code{lfl_test}.}
\item{k}{Number of projected portfolios, at most \eqn{\min(N,T-p-1)}.
Defaults to the smaller of \eqn{N} and half the sample size rounded down,
or the dimension of a supplied reference.}
\item{draws}{Number of independent Gaussian reference panels. Use zero
to compute only the projected statistic. Ignored when reusing a reference.}
\item{seed}{Optional local random seed. When omitted, random draws use
the current random number stream.}
\item{bank}{Optional numeric array of shape \code{c(N, k, B)} for
\eqn{k<N}. Each slice contains the projection directions in its columns.}
\item{reference}{A reference returned by \code{lfl_reference} for the same
dimensions. Reuses both the portfolio spaces and the null distribution.
Omit \code{bank} in this case.}
\item{reps}{Number of wild replicates for LFM.}
\item{tol, maxit}{Relative tolerance and iteration limit for the LFM
diagonal scatter equation.}
\item{signs}{Optional numeric array with shape \code{c(T, N, reps)} of
entrywise wild signs, each equal to 1 or -1.}
}
\details{
LFL averages projected intercept quadratics with unrestricted residuals.
For \eqn{k<N} each null draw uses an independent intercept coordinate and
a residual matrix of row dimension \eqn{T-p-1}, holding the projections
fixed. The upper tail counts strictly larger averages. With \eqn{k=N}
the test uses the exact Gaussian F law and skips simulation.

PY requires more than four residual degrees of freedom. It thresholds
absolute residual correlations at
\eqn{\Phi^{-1}(1-0.05/N)/\sqrt{T-p-1}}.
LFM estimates the variance by deleting each ordered pair of dates and
splitting the remaining sample chronologically. It uses factor-only
regressions on both halves, and requires full rank after deletion.
Each wild replicate multiplies unrestricted residuals by entrywise
Rademacher signs before refitting the restricted model and diagonal
scatter. PY and LFM use standard normal upper tails.
}
\value{
The tests return objects of class \code{htest} with \code{statistic} and
\code{p.value}. For LFL with \eqn{k<N} and zero reference draws the
p-value is \code{NA}. LFM also returns the uncorrected \code{quadratic},
bootstrap \code{bias}, split \code{trace}, diagonal \code{scale} and
number of \code{iterations}. The calibration function returns an
\code{lfl_reference} list of \code{dimensions}, projection \code{bank}
and sorted null \code{values}.
}
\references{
Lan, W., Feng, L. and Luo, R. (2018). Testing high-dimensional linear
asset pricing models. \emph{Journal of Financial Econometrics}, 16, 191--210.

Pesaran, M. H. and Yamagata, T. (2024). Testing for alpha in linear factor
pricing models with a large number of securities.
\emph{Journal of Financial Econometrics}, 22, 407--460.

Liu, B., Feng, L. and Ma, Y. (2023). High-dimensional alpha test of
linear factor pricing models with heavy-tailed distributions.
\emph{Statistica Sinica}, 33, 1389--1410.
}
\examples{
set.seed(8)
Y <- matrix(rnorm(24 * 16), 24, 16)
F <- matrix(rnorm(24 * 2), 24, 2)
# Small run for illustration
ref <- lfl_reference(24, 16, 2, B = 10, draws = 19, seed = 3)
lfl_test(Y, F, reference = ref)
py_test(Y, F)
lfm_test(Y, F, reps = 10, seed = 7)
}
\seealso{\code{\link{alpha_are}}}
