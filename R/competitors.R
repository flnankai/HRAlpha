# Competing joint tests. Both the residuals and the normalized intercept
# coordinate are expressed in the orthonormal basis used by the HR test.
.bench_fit <- function(d) {
    b <- crossprod(d$X, d$Y)
    list(v = b[1L, ], E = d$Y - d$X %*% b)
}

.bench_result <- function(stat, nm, pval, method, ...) {
    names(stat) <- nm
    structure(list(statistic = stat, p.value = unname(pval),
                   alternative = "greater", method = method,
                   data.name = "excess returns Y and factors F", ...),
              class = "htest")
}

.lfl_design <- function(T, N, p, B, k) {
    T <- .int(T, "T", 2L)
    N <- .int(N, "N")
    p <- .int(p, "p", 0L)
    B <- .int(B, "B")
    if (is.null(k)) k <- min(N, T %/% 2L)
    k <- .int(k, "k")
    if (k > min(N, T - p - 1L)) stop("LFL requires k <= min(N, T - p - 1)")
    c(T = T, N = N, p = p, B = B, k = k)
}

# The triangular solve evaluates each projection quadratic without an inverse.
.lfl_score <- function(v, e, T, bank) {
    if (is.null(bank)) {
        z <- backsolve(chol(crossprod(e)), v, transpose = TRUE)
        return(T * sum(z^2))
    }
    y <- rbind(e, v)
    nr <- nrow(y)
    values <- vapply(bank, function(a) {
        x <- y %*% a
        g <- chol(crossprod(x[-nr, , drop = FALSE]))
        sum(backsolve(g, x[nr, ], transpose = TRUE)^2)
    }, numeric(1L))
    T * mean(values)
}

lfl_reference <- function(T, N, p, B = 1000L, k = NULL, draws = 1000L,
                          seed = NULL, bank = NULL) {
    dims <- .lfl_design(T, N, p, B, k)
    k <- dims[["k"]]
    draws <- .int(draws, "draws", 0L)
    if (k == N) {
        if (!is.null(bank)) stop("Omit bank for k = N")
        return(structure(list(dimensions = dims, bank = NULL,
                              values = numeric()), class = "lfl_reference"))
    }
    if (!is.null(bank) && (!is.numeric(bank) || length(dim(bank)) != 3L ||
            any(dim(bank) != c(N, k, B)) || any(!is.finite(bank))))
        stop("bank must be a finite numeric N by k by B array")
    .with_seed(seed, {
        spaces <- if (is.null(bank)) {
            lapply(seq_len(B), function(i)
                matrix(stats::rnorm(N * k), N, k) / sqrt(N))
        } else {
            lapply(seq_len(B), function(i) matrix(bank[, , i], N, k))
        }
        df <- T - p - 1L
        scores <- vapply(seq_len(draws), function(i) {
            e <- matrix(stats::rnorm(df * N), df, N)
            v <- stats::rnorm(N)
            .lfl_score(v, e, T, spaces)
        }, numeric(1L))
        structure(list(dimensions = dims, bank = spaces, values = sort(scores)),
                  class = "lfl_reference")
    })
}

lfl_test <- function(Y, F, B = 1000L, k = NULL, reference = NULL,
                     draws = 1000L, seed = NULL, bank = NULL) {
    d <- .check_data(Y, F)
    if (!is.null(reference)) {
        if (!inherits(reference, "lfl_reference") || !is.null(bank))
            stop("Supply an lfl_reference object without another bank")
        if (missing(B)) B <- reference$dimensions[["B"]]
        if (is.null(k)) k <- reference$dimensions[["k"]]
    }
    dims <- .lfl_design(d$T, d$N, d$p, B, k)
    k <- dims[["k"]]
    if (is.null(reference)) {
        reference <- lfl_reference(d$T, d$N, d$p, B, k, draws, seed, bank)
    } else if (!identical(reference$dimensions, dims)) {
        stop("LFL reference does not match T, N, p, B and k")
    }
    fit <- .bench_fit(d)
    w <- .lfl_score(fit$v, fit$E, d$T, reference$bank)
    if (k == d$N) {
        nu <- d$T - d$N - d$p
        prob <- stats::pf(w * nu / (d$N * d$T), d$N, nu, lower.tail = FALSE)
    } else {
        prob <- if (length(reference$values)) mean(reference$values > w) else NA_real_
    }
    .bench_result(w, "W", prob, "Projected least squares (LFL)",
                  k = k, B = B, draws = length(reference$values))
}

py_test <- function(Y, F) {
    r <- .py_grid(Y, F)
    .bench_result(r$statistic, "Z", r$p.value,
                  "Thresholded intercept test (PY)", cutoff = r$cutoff)
}

.py_grid <- function(Y, F, shifts = NULL) {
    d <- .check_data(Y, F)
    df <- d$T - d$p - 1L
    if (df <= 4L) stop("PY requires T - p - 1 > 4")
    fit <- .bench_fit(d)
    g <- crossprod(fit$E)
    a <- diag(g)
    if (any(a <= 0)) stop("PY requires positive residual sums of squares")
    cutoff <- stats::qnorm(0.05 / d$N, lower.tail = FALSE) / sqrt(df)
    r <- g / sqrt(outer(a, a))
    diag(r) <- 0
    r[abs(r) <= cutoff] <- 0
    v <- if (is.null(shifts)) matrix(fit$v, 1L) else
        sweep(shifts * sqrt(d$H), 2L, fit$v, "+")
    z <- ((df - 2) * drop(v^2 %*% (1 / a)) - d$N) /
        sqrt(2 * (df - 1) / (df - 4) * (d$N + sum(r^2)))
    list(statistic = z, p.value = stats::pnorm(z, lower.tail = FALSE),
         cutoff = cutoff)
}

.lfm_scale <- function(z, h, tol, maxit, start = NULL) {
    sq <- z^2
    N <- ncol(z)
    ds <- if (is.null(start)) colMeans(sq) else start
    for (i in seq_len(maxit)) {
        if (any(!is.finite(ds)) || any(ds <= 0))
            stop("LFM requires positive diagonal scales")
        inv <- 1 / drop(sq %*% (1 / ds))
        if (any(!is.finite(inv))) stop("LFM encountered a zero residual row")
        cur <- (N / nrow(z)) * drop(crossprod(sq, inv))
        if (max(abs(cur / ds - 1)) <= tol) {
            v <- drop(crossprod(z, h * sqrt(inv)))
            return(list(q = N * (sum(v^2 / ds) / sum(h^2) - 1),
                        scale = ds, iterations = i))
        }
        ds <- cur
    }
    stop("LFM diagonal scale failed to converge")
}

# Deleting a pair changes the chronological split in just three ways.
# Sherman-Morrison updates yield the two prediction errors up to positive
# scalar factors, which cancel in their spatial signs.
.lfm_trace <- function(z, f, h) {
    T <- nrow(z)
    mid <- T %/% 2L
    lo <- seq_len(mid)
    hi <- (mid + 1L):T
    hh <- h^2
    fit <- function(rows) {
        g <- matrix(0, T, T)
        if (!ncol(f)) return(list(r = z, P = g, g = g))
        x <- f[rows, , drop = FALSE]
        w <- t(solve(crossprod(x), t(f)))
        r <- z - w %*% crossprod(x, z[rows, , drop = FALSE])
        g[, rows] <- tcrossprod(w, x)
        den <- 1 - diag(g)
        if (any(den <= 1e-12)) stop("Singular LFM half-sample factor design")
        list(r = r, P = sweep(g, 2L, den, "/"), g = g)
    }
    block <- function(i, j, cut, reverse = FALSE) {
        a <- fit(seq_len(cut))
        b <- fit((cut + 1L):T)
        if (!reverse) {
            g <- if (cut > mid) a$g else b$g
            det2 <- outer(1 - diag(g)[i], 1 - diag(g)[i]) - g[i, i]^2
            if (any(det2[upper.tri(det2)] <= 1e-12))
                stop("Singular LFM pair-deleted factor design")
        }
        evaluate <- function(i, j) {
            ai <- a$r[i, , drop = FALSE]
            aj <- a$r[j, , drop = FALSE]
            bi <- b$r[i, , drop = FALSE]
            bj <- b$r[j, , drop = FALSE]
            x <- a$P[i, j, drop = FALSE]
            y <- t(b$P[j, i, drop = FALSE])
            num <- tcrossprod(ai, bj) + sweep(x, 2, rowSums(aj * bj), "*") +
                y * rowSums(ai * bi) + x * y * tcrossprod(bi, aj)
            d1 <- x * (2 * tcrossprod(ai, aj) + sweep(x, 2, rowSums(aj^2), "*")) +
                rowSums(ai^2)
            d2 <- sweep(y * (2 * tcrossprod(bi, bj) + y * rowSums(bi^2)),
                        2, rowSums(bj^2), "+")
            if (!reverse) diag(num) <- 0
            if (any(d1 <= 0) || any(d2 <= 0)) stop("Zero LFM prediction error")
            sum(outer(hh[i], hh[j]) * num^2 / (d1 * d2))
        }
        ans <- evaluate(i, j)
        if (reverse) ans <- ans + evaluate(j, i)
        ans
    }
    total <- block(lo, lo, mid + 1L) + block(hi, hi, mid - 1L) +
        block(lo, hi, mid, TRUE)
    if (!is.finite(total) || total <= 0) stop("Invalid LFM split trace")
    ncol(z)^2 * total / (sum(hh) * (sum(hh) - 1))
}

lfm_test <- function(Y, F, reps = 100L, seed = NULL, tol = 1e-7,
                     maxit = 500L, signs = NULL) {
    r <- .lfm_grid(Y, F, NULL, reps, seed, tol, maxit, signs)
    .bench_result(r$statistic, "Z", r$p.value,
                  "Spatial signs with wild bias correction (LFM)",
                  quadratic = r$quadratic, bias = r$bias, trace = r$trace,
                  scale = r$scale, iterations = r$iterations, reps = reps)
}

# An intercept shift changes restricted residuals but leaves unrestricted
# residuals unchanged. Refit the sign scales and trace at every grid point.
.lfm_grid <- function(Y, F, shifts, resamples, seed = NULL,
                      tol = 1e-7, maxit = 500L, signs = NULL) {
    d <- .check_data(Y, F)
    reps <- .int(resamples, "reps")
    maxit <- .int(maxit, "maxit")
    if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
        stop("tol must be a finite positive number")
    if (d$H <= 1 || d$N < 2L || d$T < max(4L, 2L * (d$p + 1L)))
        stop("LFM requires H > 1, N >= 2 and T >= max(4, 2p + 2)")
    if (!is.null(signs) && (!is.numeric(signs) || length(dim(signs)) != 3L ||
            any(dim(signs) != c(d$T, d$N, reps)) || any(!signs %in% c(-1, 1))))
        stop("signs must be a T by N by reps array of -1 and 1")
    f <- d$X[, -1L, drop = FALSE]
    h <- d$X[, 1L] * sqrt(d$H)
    E <- .bench_fit(d)$E
    restrict <- function(y) if (d$p) y - f %*% crossprod(f, y) else y
    z <- restrict(d$Y)
    calc <- function(y) {
        obs <- .lfm_scale(y, h, tol, maxit)
        obs$trace <- .lfm_trace(sweep(y, 2L, sqrt(obs$scale), "/"), f, h)
        obs
    }
    fits <- if (is.null(shifts)) list(calc(z)) else
        lapply(seq_len(nrow(shifts)), function(i) calc(z + outer(h, shifts[i, ])))
    obs <- fits[[1L]]
    tr <- vapply(fits, `[[`, numeric(1L), "trace")
    q <- vapply(fits, `[[`, numeric(1L), "q")
    boot <- .with_seed(seed, vapply(seq_len(reps), function(i) {
        s <- if (is.null(signs))
            sample.int(2L, length(E), replace = TRUE) * 2L - 3L else signs[, , i]
        .lfm_scale(restrict(E * s), h, tol, maxit, obs$scale)$q
    }, numeric(1L)))
    delta <- mean(boot)
    stat <- (q - delta) / sqrt(2 * tr)
    list(statistic = stat, p.value = stats::pnorm(stat, lower.tail = FALSE),
         quadratic = q, trace = tr, bias = delta,
         scale = obs$scale, iterations = obs$iterations)
}

# One Cholesky factorization per space handles all signal directions.
.lfl_grid <- function(Y, F, shifts, B, k, reference = NULL, seed = NULL, bank = NULL) {
    d <- .check_data(Y, F)
    dims <- .lfl_design(d$T, d$N, d$p, B, k)
    k <- dims[["k"]]
    if (is.null(reference)) {
        reference <- lfl_reference(d$T, d$N, d$p, B, k, 0L, seed, bank)
    } else if (!identical(reference$dimensions, dims)) {
        stop("LFL reference does not match T, N, p, B and k")
    }
    fit <- .bench_fit(d)
    v <- sweep(shifts * sqrt(d$H), 2L, fit$v, "+")
    if (k == d$N) {
        g <- chol(crossprod(fit$E))
        w <- d$T * colSums(backsolve(g, t(v), transpose = TRUE)^2)
        nu <- d$T - d$N - d$p
        prob <- stats::pf(w * nu / (d$N * d$T), d$N, nu, lower.tail = FALSE)
    } else {
        w <- numeric(nrow(v))
        for (a in reference$bank) {
            g <- chol(crossprod(fit$E %*% a))
            w <- w + colSums(backsolve(g, t(v %*% a), transpose = TRUE)^2)
        }
        w <- w * d$T / B
        prob <- if (length(reference$values))
            1 - findInterval(w, reference$values) / length(reference$values) else
            rep(NA_real_, length(w))
    }
    list(statistic = w, p.value = prob)
}
