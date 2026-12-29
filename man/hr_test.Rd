\name{hr_test}
\alias{hr_test}
\alias{hr_fit}
\title{Calibrated Average of Projected HR Statistics}
\description{
Test whether all asset pricing errors are zero. Fit a
Hettmansperger--Randles (HR) regression in each projected space and
calibrate the standardized average using the estimated overlap.
}
\usage{
hr_test(Y, F = NULL, B = 1000L, k = NULL, reference = NULL,
        L = 1000L, Lstar = 49999L, seed = NULL, bank = NULL,
        tol = 1e-6, maxit = 2000L, details = FALSE)

hr_fit(Y, F = NULL, tol = 1e-6, maxit = 2000L)
}
\arguments{
\item{Y}{Finite numeric matrix or data frame of excess returns. For
\code{hr_fit}, supply a single projected response with \eqn{k} columns.}
\item{F}{Factor matrix in date order without a constant. The default
\code{NULL} fits the intercept alone.}
\item{B}{Number of Gaussian projections. An omitted argument inherits
the value in a supplied reference.}
\item{k}{Projected dimension satisfying \eqn{1\le k\le N} and
\eqn{k<T-p-1}. The default is the smaller of \eqn{N} and
\eqn{\lfloor T/2\rfloor}, or the supplied reference dimension.}
\item{reference}{A compatible \code{\link{hr_reference}} object.
For a new reference the observed factors are held fixed.}
\item{L, Lstar}{Number of marginal Gaussian fits and number of draws
per correlation grid point for a new reference. Use larger samples when
accurate tail probabilities are needed.}
\item{seed}{Optional integer seed. The previous R random state is
restored when a seed is supplied.}
\item{bank}{Optional numeric array of dimension \eqn{N} by \eqn{k}
by \eqn{B}. Its slices multiply \code{Y} on the right. The full-space
branch uses the identity basis.}
\item{tol}{Positive relative leverage tolerance below one.}
\item{maxit}{Iteration limit per fit.}
\item{details}{Return the individual projection diagnostics and the
calibration object on success.}
}
\details{
The weight iteration starts from deleted distances. If \eqn{c=k/T}
and \eqn{l_i} denotes the current leverage of the weighted residuals,
the multiplier is \eqn{\exp\{(c-l_i)/(2c(1-c))\}}. We renormalize the
weights to have mean one and stop when the maximum relative leverage
error falls below \code{tol}. The statistic is
\eqn{(\sum_b W_b-\sum_b M_b)/\sum_b S_b}. The overlap uses the
squared Frobenius norm of the sum of the residual projectors.

The design must have full rank. The numerical solver requires all
design leverages strictly below \eqn{1-k/T}. This check alone does
not guarantee a solution. An unresolved observed projection makes the
entire test a nonrejection with probability value one. Inspect
\code{failed}, \code{reason} and \code{index}. When \eqn{k=N}, fitting
one basis suffices by affine invariance and the marginal rank is used.
}
\value{
\code{hr_test} returns an \code{htest} with \code{statistic},
\code{p.value}, \code{W}, \code{M}, \code{S} (projection means),
\code{rho} (estimated overlap), \code{xi} (clipped overlap),
\code{iterations}, \code{error}, and \code{failed}. On success,
\code{details = TRUE} adds \code{projections} and \code{reference}.

\code{hr_fit} returns a list with convergence diagnostics. A successful
fit contains the estimated \code{alpha}, coefficient matrix \code{beta}
in the normalized design basis, \code{weights}, trace-normalized
\code{shape}, residual \code{projector}, the three components and
the standardized \code{statistic}.
}
\seealso{\code{\link{hr_reference}}, \code{\link{compare_tests}}}
\examples{
d <- simulate_panel(T = 40, N = 48, seed = 12)
# Small Monte Carlo samples for illustration.
fit <- hr_test(d$Y, d$F, B = 5, k = 12, L = 40, Lstar = 199,
               seed = 431, details = TRUE)
fit
fit$projections
a <- hr_fit(d$Y[, 1:8], d$F)
a$alpha
}
