library(HRAlpha)

designs <- paper_designs()
stopifnot(nrow(designs) == 18L, !anyDuplicated(designs))
set.seed(321)
prior <- .Random.seed
for (i in seq_len(nrow(designs))) {
    d <- designs[i, ]
    z <- simulate_panel(d$T, d$N, d$design, d$law, seed = i)
    stopifnot(identical(dim(z$Y), c(d$T, d$N)),
              identical(dim(z$F), c(d$T, 3L)),
              identical(dim(z$shifts), c(19L, d$N)),
              all(abs(rowSums(z$shifts)) < 1e-12),
              max(abs(sqrt(rowMeans(z$shifts^2)) - z$grid$a)) < 1e-12,
              all(rowSums(z$shifts[11:19, ] != 0) == 8L))
    for (j in 0:3) {
        idx <- j * d$N / 4 + seq_len(d$N / 4)
        stopifnot(max(abs(rowSums(z$shifts[1:10, idx]))) < 1e-12)
    }
}
stopifnot(identical(prior, .Random.seed),
          inherits(try(simulate_panel(N = 14L), silent = TRUE), "try-error"),
          inherits(try(simulate_panel(signals = c(0, 0)), silent = TRUE), "try-error"))

# Independent null and evaluation panels. Check raw rankings, fractional
# boundary mass, the shared origin and paired comparison dimensions.
z <- simulate_study(designs = designs[6L, ], n_null = 4L, n_eval = 2L,
                    B = 2L, L = 20L, Lstar = 39L, lfl_draws = 5L,
                    lfm_draws = 2L, n_boot = 3L, signals = c(0, .04),
                    level = .375, seed = 881L, keep = TRUE, progress = FALSE)
u <- z$scores[[1L]]
stopifnot(identical(prior, .Random.seed), nrow(z$size) == 1L,
          nrow(z$power) == 4L, nrow(z$differences) == 6L,
          all(z$differences$lower <= z$differences$upper),
          all(u$null[, "LFL"] <= 0))
for (m in c("HR", "LFL", "PY", "LFM")) {
    a <- u$null[, m]
    cut <- sort(a)[2L]
    w <- (1.5 - sum(a < cut)) / sum(a == cut)
    stopifnot(abs(sum((a < cut) + w * (a == cut)) - 1.5) < 1e-12)
    b <- u$evaluation[, , m]
    observed <- colMeans((b < cut) + w * (b == cut))
    stopifnot(max(abs(z$power[[m]] - observed[c(1L, 1:3)])) < 1e-12)
}
