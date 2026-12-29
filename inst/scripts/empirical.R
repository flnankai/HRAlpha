library(HRAlpha)
d <- alpha_data()
fit <- refit_empirical()
print(fit)
paper <- paper_results()
stopifnot(max(abs(fit$p.value / unlist(paper$full)-1)) < 1e-9)
print(paper$rolling)
# New R streams, with reduced Monte Carlo sizes by default.
# Supply --full to refit all seven lengths at manuscript scale (expensive).
args <- commandArgs(trailingOnly=TRUE)
if ("--full" %in% args) {
    if (file.exists("rolling_refit.rds")) stop("Choose a new working directory.")
    fit <- rolling_alpha(d$Y,d$F,dates=d$dates,seed=612,progress=TRUE)
    saveRDS(fit,"rolling_refit.rds")
    print(fit$rolling)
} else {
    i <- seq_len(62L)
    demo <- rolling_alpha(d$Y[i,], d$F[i,],widths=60L,dates=d$dates[i],
                          B=10L,L=100L,Lstar=499L,lfl_draws=20L,
                          lfm_draws=10L,seed=612)
    print(demo$windows)
}
