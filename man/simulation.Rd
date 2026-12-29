\name{simulate_study}
\alias{simulate_study}
\alias{simulate_panel}
\alias{paper_designs}
\title{Factor Panels and Size-Adjusted Power for Four Alpha Tests}
\description{
Generate the simulation designs of Section 5, evaluate the four tests on
independent null and evaluation samples, and compare power at common size.
}
\usage{
paper_designs()

simulate_panel(T = 80L, N = 120L, design = "AR", law = "normal",
               signals = .04 * (0:9) / 9, seed = NULL)

simulate_study(paper = FALSE,
    designs = if (paper) paper_designs() else
        paper_designs()[1L, ],
    n_null = if (paper) 2000L else 20L,
    n_eval = if (paper) 1000L else 5L,
    B = if (paper) 1000L else 5L,
    L = if (paper) 1000000L else 100L,
    Lstar = if (paper) 49999L else 199L,
    lfl_draws = if (paper) 1000L else 99L,
    lfm_draws = if (paper) 100L else 9L,
    n_boot = if (paper) 1000L else 0L,
    signals = .04 * (0:9) / 9, level = .05, seed = 626011L,
    keep = FALSE, progress = interactive())
}
\arguments{
  \item{T, N}{Number of dates and assets. Use at least 12 dates and a
  positive multiple of eight assets. For the study, \eqn{N > \lfloor T/2\rfloor}.}
  \item{design}{One of \code{"AR"}, \code{"CS"}, or \code{"BK"}.}
  \item{law}{One of \code{"normal"}, \code{"t3"}, or \code{"mixture"}.}
  \item{signals}{Strictly increasing vector of root mean squared pricing
  errors starting at zero. The two patterns share a zero-signal panel.}
  \item{seed}{Random seed. Use \code{NULL} for the current R stream.}
  \item{paper}{Select defaults for the full paper design. This is a large
  computation. The smaller defaults illustrate the workflow only.}
  \item{designs}{Data frame as returned by \code{paper_designs()}, possibly
  a subset of rows.}
  \item{n_null, n_eval}{Numbers of independent null and evaluation panels per design.}
  \item{B}{Common number of Gaussian projections for HR and LFL.}
  \item{L, Lstar}{HR marginal reference size and number of draws for
  calibrating the HR average.}
  \item{lfl_draws}{Number of LFL reference draws.}
  \item{lfm_draws}{Number of wild resamples per panel for the LFM bias.}
  \item{n_boot}{Number of paired bootstrap draws for power differences.
  Zero skips intervals.}
  \item{level}{Nominal and size-adjusted rejection level between zero and one.}
  \item{keep}{Keep replicate-level ranking scores and HR failure indicators.}
  \item{progress}{Print the current design as the study proceeds.}
}
\details{
The three factors have independent normal entries of mean 0.15 and variance
one. Regression slopes are zero by equivariance. AR has entries
\eqn{0.3^{|i-j|}}. CS has unit diagonal and off-diagonal correlation 0.6.
BK contains four independent CS blocks. The multivariate t innovations divide
a normal vector by the square root of an independent chi-squared draw with
three degrees of freedom. Mixture innovations multiply a normal vector by
one or five with probabilities 0.7 and 0.3 and divide by \eqn{\sqrt{8.2}}.
Each date has a single common radial multiplier.

Dense pricing errors balance positive and negative signs within each block.
Sparse pricing errors have four positive and four negative entries of
magnitude \eqn{a\sqrt{N/8}} at randomly selected assets. Noise and directions
are held fixed along both curves of a given evaluation panel.

HR and LFL use the same bank of Gaussian projections of dimension
\eqn{\lfloor T/2\rfloor}, held fixed across panels. The HR reference averages
over random factor designs. The size table uses nominal p-values.
For the adjusted curves the ranking score is the p-value for HR, PY, and
LFM, and the negative average quadratic form for LFL. Each null sample
determines a critical order statistic and a fractional rejection weight at
ties so that total rejected mass equals \code{n_null * level}. An independent
evaluation sample supplies the curves, including the origin.

For CS and BK with t or mixture errors, the optional paired bootstrap resamples
null and evaluation panels independently, preserving all methods and signals
within a panel. Each draw recomputes the cutoffs. The reported bounds are
the 2.5 and 97.5 percent quantiles of the paired differences.

Fresh simulations use R random streams. Use \code{\link{paper_results}} for
the archived Monte Carlo realization used in the paper.
}
\value{
\code{paper_designs()} returns the 18-row design table.

\code{simulate_panel()} returns \code{Y} (zero-intercept excess returns),
\code{F} (factors), \code{shifts} (one pricing error vector per row), and
\code{grid} (matching pattern and signal strength).

\code{simulate_study()} returns a list with \code{size} (nominal rejection
rates and number of failed null HR panels), \code{power} (adjusted rates
and nominal rates prefixed by \code{nominal_}), \code{differences}
(pointwise intervals or \code{NULL}), \code{evaluation_failures},
\code{scores}, and \code{settings}. Rates are fractions. With
\code{keep = TRUE}, each design's \code{scores} contains a null score matrix,
an evaluation array indexed by panel, signal row and method, the signal
grid, and failure flags in null then evaluation order.
}
\examples{
paper_designs()[1:3, ]
d <- simulate_panel(design = "BK", law = "t3", seed = 77)
i <- nrow(d$grid)
Y1 <- sweep(d$Y, 2L, d$shifts[i, ], "+")
sqrt(mean(d$shifts[i, ]^2))

\dontrun{
demo <- simulate_study()
demo$size
full <- simulate_study(paper = TRUE, keep = TRUE)
saveRDS(full, "simulation.rds")
}
}
\seealso{\code{\link{hr_test}}, \code{\link{plot_power}}, \code{\link{paper_results}}}
