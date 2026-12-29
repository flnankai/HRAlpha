\name{alpha_data}
\alias{alpha_data}
\alias{refit_empirical}
\alias{rolling_alpha}
\alias{compare_tests}
\title{Portfolio Data, Joint Pricing Tests and Rolling Windows}
\description{
Read 360 consecutive months of excess returns, refit the two-factor
model or compare the four joint tests on a new data set.
}
\usage{
alpha_data()

refit_empirical()

compare_tests(Y, F, B = 1000L, k = NULL, k_lfl = NULL,
              L = 1000L, Lstar = 49999L, lfl_draws = 1000L,
              lfm_draws = 100L, seed = NULL, level = .05)

rolling_alpha(Y, F, widths = seq.int(60L, 120L, 10L),
              dates = NULL, B = 1000L, L = 100000L,
              Lstar = 49999L,
              lfl_draws = 1000L, lfm_draws = 100L, seed = NULL,
              level = .05, progress = interactive())
}
\arguments{
\item{Y, F}{Numeric matrices or data frames. Rows are dates. Columns
of \code{Y} contain excess returns. Columns of \code{F} contain
uncentered factors, with the constant excluded.}
\item{B}{Number of projections for each projection method.}
\item{k, k_lfl}{Dimensions for HR and LFL. Each defaults to the
smaller of \eqn{N} and the integer part of \eqn{T/2}.}
\item{L, Lstar}{HR marginal fits and draws per correlation grid point.}
\item{lfl_draws, lfm_draws}{LFL reference pairs and LFM sign resamples.}
\item{seed}{Optional local random seed.}
\item{level}{Test size used for decisions and rolling frequencies.}
\item{widths}{Distinct window lengths in observations.}
\item{dates}{Optional unique time labels, in the row order of \code{Y}.}
\item{progress}{Print a message for each window length.}
}
\details{
The sample runs from November 1996 to October 2026. Each group of
25 equal-weighted portfolios crosses size quintiles with quintiles of
book-to-market equity (BM), variance (VAR) or residual variance (RESVAR).
The two factors are the excess market return and SMB. All series use
percentage points. Portfolio numbers retain the original column order.

\code{refit_empirical} uses the 75-dimensional space, fixed Gaussian
reference scores and the same 100 sets of random signs as the article.
\code{compare_tests} uses new draws and shares Gaussian spaces when
the two projection dimensions coincide. The rolling analysis fixes the
projection matrices and calibration at each length. With width \eqn{w}
and \eqn{p} factors, HR uses \eqn{\min(N,\lfloor w/2\rfloor-p)}
and LFL uses \eqn{\min(N,\lfloor w/2\rfloor)}. The marginal calibration
uses the paper's Gaussian design law. A failed HR fit remains in the
denominator and has probability value one. Overlapping windows yield
descriptive rejection frequencies. For exact archived results use
\code{\link{paper_results}}. A fresh full-scale rolling run is costly.
}
\value{
\code{alpha_data} returns \code{dates} (YYYYMM), \code{Y}, \code{F},
\code{RF} (one-month risk-free rate) and \code{returns} (raw returns).
\code{refit_empirical} and \code{compare_tests} return a data frame
of methods, statistics, probabilities, decisions and failure flags.
\code{rolling_alpha} returns \code{windows} (one row per fit) and
\code{rolling} (frequencies and failure counts by length).
}
\source{Kenneth R. French Data Library, October 2026 vintage.
\url{https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html}}
\examples{
d <- alpha_data()
dim(d$Y)
refit_empirical()
i <- 1:62
r <- rolling_alpha(d$Y[i, ], d$F[i, ], widths = 60,
                   dates = d$dates[i], B = 3, L = 20, Lstar = 49,
                   lfl_draws = 9, lfm_draws = 3, seed = 8)
r$rolling
}
