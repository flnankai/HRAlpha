\name{hr_reference}
\alias{hr_reference}
\alias{hr_pvalue}
\alias{print.hr_reference}
\title{Build and Reuse the HR Null Calibration}
\description{
Generate marginal Gaussian scores and calibrate the projected average by
a Gaussian common factor and the empirical marginal quantile function.
}
\usage{
hr_reference(F, B = 1000L, k = NULL, L = 1000L, Lstar = 49999L,
             seed = NULL, random_design = FALSE, mesh = 100L,
             tol = 1e-6, maxit = 2000L)

hr_pvalue(statistic, rho, reference, full = FALSE)

\method{print}{hr_reference}(x, ...)
}
\arguments{
\item{F}{A numeric factor matrix without an intercept. For a pure
location problem provide a matrix with \eqn{T} rows and zero columns.}
\item{B}{Number of projections used to form the observed statistic.}
\item{k}{Projection dimension. Defaults to the integer part of half the
number of dates. Specify \eqn{k=N} for a full-space test.}
\item{L}{Number of marginal reference draws.}
\item{Lstar}{Monte Carlo draws per grid point for the average.}
\item{seed}{Optional nonnegative integer seed.}
\item{random_design}{If true, independently generate normal factors with
mean 0.15 and unit variance every 100 fits using the dimensions of
\code{F}. Otherwise hold \code{F} fixed.}
\item{mesh}{Number of equal subintervals of the unit interval.}
\item{tol, maxit}{Stopping tolerance and iteration limit for marginal fits.}
\item{statistic}{Numeric vector of standardized averages.}
\item{rho}{Estimated overlap, scalar or one value per statistic.}
\item{reference, x}{An object from \code{hr_reference}.}
\item{full}{Use the direct marginal upper-tail rank for \eqn{k=N}.}
\item{...}{Reserved for print methods.}
}
\details{
A failed marginal fit contributes zero. At correlation \eqn{x}, each of
the \eqn{B} standard normals is the sum of a common term with variance
\eqn{x} and an independent term with variance \eqn{1-x}. Each normal
probability is transformed by the empirical marginal quantile. Grid
points share a normal stream. The sorted averages are calculated on
demand and cached in memory. A strict lower-tail count retains ties in
the upper tail. The test interpolates probabilities at the adjacent
grid points after clipping \code{rho} to the unit interval.

Section 5 uses one million marginal fits per sample length and 49,999
draws per grid point. The rolling study uses 100,000 marginal fits
per length. The full sample uses 10,000 marginal fits at the observed
design. Use \code{\link{paper_results}} for those archived runs.
}
\value{
The returned list stores sorted scores and the number of failed fits.
It also records the design, simulation settings and a cache. \code{hr_pvalue} returns one probability per statistic.
The print method returns its input invisibly.
}
\examples{
d <- simulate_panel(T = 40, N = 48, seed = 47)
r <- hr_reference(d$F, B = 8, k = 10, L = 40,
                  Lstar = 99, seed = 31)
hr_pvalue(c(0.1, 0.8), rho = 0.25, reference = r)
hr_test(d$Y, d$F, reference = r, seed = 100)
}
