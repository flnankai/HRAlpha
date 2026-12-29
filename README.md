# HRAlpha 1.0.0

**A Robust Random Projection Test for Alpha under Strong Dependence and Heavy Tails**  
Ping Zhao, School of Mathematical Sciences, Tiangong University  
Long Feng, School of Statistics and Data Science, Nankai University

## Installation and replication

Use R 4.1 or later with its standard packages. The R functions run offline and need no compiler. In R, open the folder containing the source archive and run

~~~r
install.packages("HRAlpha_1.0.0.tar.gz", repos = NULL, type = "source")
library(HRAlpha)
paper <- reproduce_paper("results")
stopifnot(all(paper$checks$passed))
paper$full
paper$rolling
~~~

From a source checkout, run R CMD INSTALL . at the project root. For the manual, use help(package = "HRAlpha"). A Chinese guide is available at system.file("Guide-zh.md", package = "HRAlpha").

### Outputs for the article

The R code reconstructs the following outputs from the simulation ranks, decisions, test statistics, calibration draws and window records. The output directory is protected against accidental overwrites. To replace its named files deliberately, set overwrite = TRUE.

| Manuscript | R result | Output |
| --- | --- | --- |
| Table 1 | paper$size | size.csv, with rejection proportions and HR failures |
| Figures 1 to 4 | paper$power | dense80.pdf, dense100.pdf, sparse80.pdf, sparse100.pdf and power.csv |
| Power comparisons | paper$differences | differences.csv, with recomputed gaps and archived paired bootstrap intervals |
| Table 2 | paper$full | full.csv, with four full-sample probabilities |
| Table 3 | paper$rolling | rolling.csv and the 1,897 individual records in windows.csv |
| Numerical checks | paper$checks | validation.csv |

All CSV probabilities are proportions. Curves use percentages. The two signal directions share their zero-signal sample. The nominal indicator includes the five percent boundary. For common size, each method is ranked against 2,000 null draws. The projected least-squares ranking uses the negative quadratic average to retain its continuous ordering. The exact fraction of ties at the cutoff supplies the desired null rejection rate. R graphics implement the same numerical curves as the article.

## New returns

Rows are dates. Supply N excess returns in Y and p uncentered factors in F, with no constant column. Both inputs must be finite and aligned. Use hr_fit for an individual low-dimensional regression. The following short example uses small Monte Carlo samples.

~~~r
d <- simulate_panel(T = 40, N = 48, design = "CS", law = "t3", seed = 6)
fit <- hr_test(d$Y, d$F, B = 20, k = 16, L = 100, Lstar = 499,
               seed = 41, details = TRUE)
fit
head(fit$projections)
compare_tests(d$Y, d$F, B = 20, k = 16, k_lfl = 16, L = 100,
              Lstar = 499, lfl_draws = 49, lfm_draws = 10, seed = 41)
~~~

The HR statistic divides the mean centered quadratic by the mean scale. It estimates overlap from the sum of the residual projectors. The calibration uses empirical quantiles and a common Gaussian component. Equal tail observations count against rejection. A failed observed fit gives p = 1 with a diagnostic in fit$reason. A failed marginal draw contributes zero. For full dimension HR uses direct ranks and LFL uses its F law.

The default projection count is 1,000. The generic HR interface uses 1,000 marginal draws for exploratory work. Increase L for precise inference. For repeated tests at the same factor design, pass the same reference from hr_reference. Use lfl_reference to reuse the LFL spaces and null draws. A non-null seed restores the caller's random state after the function returns.

## Portfolio application

~~~r
d <- alpha_data()
dim(d$Y)
refit_empirical()
paper_results()$rolling
~~~

The panel combines 75 equal-weighted U.S. portfolios and two factors, Mkt-RF and SMB. It covers November 1996 to October 2026 in percentage points. refit_empirical() fits the four tests to the original panel using the full-sample Gaussian reference and original signs. rolling_alpha() fits new samples with HR dimension floor(w/2) minus p, capped at N. LFL uses floor(w/2), capped at N. A fresh rolling run uses new random numbers. Use paper_results() for the exact archived estimates. Rolling rejection rates describe overlapping samples and are not estimates of power under known alternatives.

## Simulation and power

~~~r
paper_designs()
x <- simulation_draws(6)
colMeans(x$null$reject)
plot_power(T = 100, pattern = "sparse")
alpha_are("mixture")
trial <- simulate_study(keep = TRUE)
~~~

The 18 designs cross two panel sizes, AR, CS and BK correlation, and three distributions. The variance mixture uses a common date-specific scale with high-scale probability 0.30. The ten signal amplitudes run from 0 to 0.04. For independent experiments at full scale use simulate_study(paper = TRUE, keep = TRUE). This is computationally intensive. It uses 1,000 projections, 2,000 calibration panels, 1,000 evaluation panels and one million marginal fits for each sample length. Simulations use R streams. The original programs use NumPy streams and accelerated solvers.

## Complete project

The project ZIP supplies the full simulation scores, reference arrays, input files, original programs, validation scripts and a guide in REPLICATION.md. original_code() extracts the original programs and raw input files from the installed package. The large intermediate arrays are in the project ZIP. Python and a compatible C++ compiler are required only for optional runs with the original implementation.

The French Data Library supplies the original four files. The files retain their original notices. Use citation("HRAlpha") for the manuscript citation.
