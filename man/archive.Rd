\name{simulation_draws}
\alias{simulation_draws}
\alias{original_code}
\title{Access Per-Replication Ranks and the Original Programs}
\description{
Inspect the archived simulation ordering or extract the Python and
C++ sources and the four original data files without executing any code.
}
\usage{
simulation_draws(case = 1L)

original_code(outdir)
}
\arguments{
\item{case}{Row number in \code{\link{paper_designs}}.}
\item{outdir}{Path to a new directory.}
}
\details{
The ordering variable is the probability for HR, PY and LFM and the
negative projection average for LFL. Smaller values give stronger
evidence against the null. Each encoded value retains the number
of null scores strictly below it and whether it ties a null score.
This suffices to recover the fractional rejection weight at the
empirical cutoff. The zero-signal sample is common to both directions.
The full project ZIP includes the original floating-point scores,
reference arrays and build scripts for extensive reruns.
}
\value{
\code{simulation_draws} returns \code{design}, \code{grid},
\code{failed} and two lists of arrays called \code{null} and
\code{evaluation}. Both include \code{below}, \code{tied} and
\code{reject} (nominal five percent decision). The dimensions are
2000 by 4 for the null and 1000 by 19 by 4 for evaluation.
\code{original_code} invisibly returns paths to the extracted files.
}
\examples{
x <- simulation_draws(6)
x$design
colMeans(x$null$reject)
dim(x$evaluation$below)
}
