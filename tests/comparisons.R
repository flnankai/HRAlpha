library(HRAlpha)
set.seed(912)
for (n in 14:15) {
    y <- matrix(rnorm(n * 6), n, 6)
    f <- matrix(rnorm(n * 2), n, 2)
    # Full space and direct intercept least squares.
    fit <- lm.fit(cbind(1, f), y)
    h <- lm.fit(f, rep(1, n))$residuals
    v <- fit$coefficients[1, ] * sqrt(sum(h^2))
    g <- crossprod(fit$residuals)
    direct <- n * drop(crossprod(v, solve(g, v)))
    ls <- lfl_test(y, f)
    stopifnot(abs(ls$statistic - direct) < 1e-9,
              abs(ls$p.value - pf(direct * (n - 8) / (6 * n),
                                  6, n - 8, lower.tail = FALSE)) < 1e-10)
    a <- array(rnorm(6 * 3 * 4), c(6, 3, 4))
    ref <- lfl_reference(n, 6, 2, 4, 3, 10, 4, a)
    res <- lfl_test(y, f, reference = ref)
    direct <- n * mean(vapply(1:4, function(i) {
        w <- drop(v %*% a[, , i])
        sum(w * solve(crossprod(a[, , i], g %*% a[, , i]), w))
    }, numeric(1)))
    stopifnot(abs(res$statistic - direct) < 1e-10,
              res$p.value == mean(ref$values > direct))
    ss <- lfm_test(y, f, reps = 4, seed = 1)
    # Direct ordered deletions verify both even and odd sample splits.
    vtot <- 0
    pred <- function(i, use) {
        fit <- lm.fit(f[use, ], y[use, ])
        u <- (y[i, ] - drop(f[i, ] %*% fit$coefficients)) / sqrt(ss$scale)
        u / sqrt(sum(u^2))
    }
    for (i in seq_len(n)) for (j in setdiff(seq_len(n), i)) {
        use <- setdiff(seq_len(n), c(i, j))
        ix <- seq_len(length(use) %/% 2L)
        a <- pred(i, use[ix])
        b <- pred(j, use[-ix])
        vtot <- vtot + (h[i] * h[j] * sum(a * b))^2
    }
    direct <- 6^2 * vtot / (sum(h^2) * (sum(h^2) - 1))
    stopifnot(abs(ss$trace - direct) < 1e-8)
    stopifnot(abs(py_test(y, f)$statistic - py_test(2 * y, f)$statistic) < 1e-9)
}
