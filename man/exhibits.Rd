\name{paper_results}
\alias{paper_results}
\alias{plot_power}
\alias{reproduce_paper}
\title{Reconstruct the simulation and portfolio exhibits}
\description{
Rebuild the three tables and four power figures from the numerical archive
for \emph{A Robust Random Projection Test for Alpha under Strong Dependence
and Heavy Tails}. These functions run offline. They use stored simulation
ranks, test statistics and calibration data. They do not refit the regressions.
}
\usage{
paper_results()

plot_power(power = paper_results()$power, T = 80L,
           pattern = c("dense", "sparse"), nominal = FALSE)

reproduce_paper(outdir, overwrite = FALSE)
}
\arguments{
\item{power}{A data frame or a list with a \code{power} data frame. Required
columns are \code{T}, \code{N}, \code{design} (AR, CS or BK),
\code{law} (normal, t3 or mixture), \code{pattern}, \code{a} (signal strength),
and probabilities in \code{HR}, \code{LFL}, \code{PY}, \code{LFM}.
For nominal power, prefix the four method columns with \code{nominal_}.}
\item{T}{Number of dates. The archived experiments use 80 or 100.}
\item{pattern}{Choose dense within-group contrasts or eight nonzero pricing errors.}
\item{nominal}{Plot empirical rejection rates at the nominal level if true.
The default plots power adjusted to a common size of five percent.}
\item{outdir}{A directory to create or use for the exports.}
\item{overwrite}{Allow existing files with the output names to be replaced.}
}
\details{
The simulated size uses 2,000 null samples per design. The archive preserves
the nominal rejection decision for each sample and the ordering of each
test score against all null scores. LFL uses the ordering of its unrounded
statistic for size adjustment. The 101st smallest null score defines the
boundary. The weight assigned to ties makes the sum of null weights equal to
100. Adjusted power averages these weights over 1,000 independent evaluation
panels. Each panel contributes to all amplitudes. Both signal patterns use
the same zero-signal observations.

The full-sample HR probability uses 10,000 null values. The remaining
full-sample probabilities use the stored statistics and their F or normal
reference laws. Rolling HR probabilities use the two endpoint ranks and
fitted correlation. Rolling LFL probabilities use the stored null sample
for the given window length. PY and LFM use the archived window probabilities.
Rolling rates count probabilities at or below 0.05.

The calculation writes no files unless \code{reproduce_paper} is called
or a graphics device is opened. CSV files use probabilities on the unit
scale. The vector PDF figures display percentages and use a dashed line
at five percent. In the original archive the codes RP and SS denote
LFL and LFM respectively.
}
\value{
\code{paper_results} returns a list of data frames.
\describe{
\item{size}{Nominal rejection rates for 18 null designs. The failures
column counts null panels with at least one unsuccessful HR projection.}
\item{power}{Size-adjusted and nominal power at ten signal values for
each design and each signal pattern.}
\item{full}{Four full-sample probabilities for 75 portfolios and 360 months.}
\item{rolling}{Rejection rates at seven window lengths.}
\item{windows}{Dates, dimensions and probabilities for 1,897 rolling
windows. The column \code{k} refers to HR.}
\item{differences}{The 432 adjusted power differences recomputed in R as HR
minus the named benchmark. The bounds \code{lower} and \code{upper} are
the archived pointwise percentile limits from 1,000 paired bootstrap
resamples. This function does not rerun the bootstrap.}
\item{checks}{Comparisons against separately stored numerical summaries.
Each row reports a count, maximum absolute error and pass flag. The tolerance
is relative at \eqn{10^{-10}} for full-sample probabilities and absolute at
\eqn{10^{-12}} elsewhere. The interval limits are excluded from this check.}
}
\code{plot_power} invisibly returns the rows used in the plot.

\code{reproduce_paper} invisibly returns the same list as \code{paper_results}
with a \code{files} vector of the output paths. The CSV files use the list
element names except for \code{checks}, written to \file{validation.csv}.
Each PDF shows nine panels. The four files are \file{dense80.pdf}, \file{dense100.pdf}, \file{sparse80.pdf}
and \file{sparse100.pdf}.
}
\examples{
paper <- paper_results()
stopifnot(all(paper$checks$passed))
paper$full
paper$rolling
plot_power(paper, T = 100, pattern = "sparse")
\dontrun{
result <- reproduce_paper("paper-results")
result$files
}
}
