# Design rows follow the order of Table 1.
paper_designs <- function() {
    data.frame(T = rep(c(80L, 100L), each = 9L),
               N = rep(c(120L, 200L), each = 9L),
               design = rep(c("AR", "CS", "BK"), each = 3L, times = 2L),
               law = rep(c("normal", "t3", "mixture"), times = 6L),
               stringsAsFactors = FALSE)
}

.sim_design <- function(T, N, design, law) {
    T <- .int(T, "T", 12L)
    N <- .int(N, "N", 8L)
    if (N %% 8L) stop("N must be a multiple of eight for balanced contrasts.")
    if (length(design) != 1L || !design %in% c("AR", "CS", "BK"))
        stop("Choose one of AR, CS, BK.")
    if (length(law) != 1L || !law %in% c("normal", "t3", "mixture"))
        stop("Choose one of normal, t3, mixture.")
    invisible(NULL)
}

.sim_grid <- function(signals) {
    if (!is.numeric(signals) || !length(signals) || any(!is.finite(signals)) ||
        signals[1L] != 0 || any(diff(signals) <= 0))
        stop("signals must start at zero and increase strictly.")
    data.frame(pattern = c("dense", rep(c("dense", "sparse"),
                                        each = length(signals) - 1L)),
               a = c(0, rep(signals[-1L], 2L)), stringsAsFactors = FALSE)
}

.sim_panel <- function(T, N, design, law, grid) {
    F <- matrix(stats::rnorm(T * 3L, mean = .15), T, 3L)
    Y <- matrix(stats::rnorm(T * N), T, N)
    if (design == "AR") {
        for (j in 2:N) Y[, j] <- .3 * Y[, j - 1L] + sqrt(.91) * Y[, j]
    } else {
        m <- if (design == "CS") 1L else 4L
        common <- matrix(stats::rnorm(T * m), T, m)
        Y <- sqrt(.4) * Y + sqrt(.6) * common[, rep(seq_len(m), each = N / m),
                                              drop = FALSE]
    }
    # One radial multiplier per date, shared across the cross section.
    if (law == "t3") Y <- Y / sqrt(stats::rchisq(T, df = 3))
    if (law == "mixture")
        Y <- Y * ifelse(stats::runif(T) < .3, 5, 1) / sqrt(8.2)
    dense <- as.vector(replicate(4L, sample(rep(c(-1, 1), each = N / 8))))
    sparse <- sample(c(rep(c(-1, 1), each = 4L), numeric(N - 8L))) * sqrt(N / 8)
    shifts <- rbind(dense, sparse)[grid$pattern, , drop = FALSE] * grid$a
    rownames(shifts) <- NULL
    list(Y = Y, F = F, shifts = shifts, grid = grid)
}

simulate_panel <- function(T = 80L, N = 120L, design = "AR", law = "normal",
                           signals = .04 * (0:9) / 9, seed = NULL) {
    .sim_design(T, N, design, law)
    grid <- .sim_grid(signals)
    .with_seed(seed, .sim_panel(T, N, design, law, grid))
}

# Rank smaller scores first. Splitting the mass at the boundary achieves
# exactly level * length(null) rejections even when many p-values coincide.
.sim_cut <- function(null, level) {
    mass <- length(null) * level
    j <- min(length(null), floor(mass) + 1L)
    point <- sort.int(null, partial = j)[j]
    weight <- (mass - sum(null < point)) / sum(null == point)
    c(cutoff = point, weight = weight)
}

.sim_adjust <- function(null, alt, level) {
    ans <- vapply(seq_len(ncol(null)), function(i) {
        cw <- .sim_cut(null[, i], level)
        u <- matrix(alt[, , i], nrow = dim(alt)[1L])
        colMeans((u < cw[1L]) + cw[2L] * (u == cw[1L]))
    }, numeric(dim(alt)[2L]))
    ans <- matrix(ans, ncol = ncol(null))
    colnames(ans) <- colnames(null)
    ans
}

.sim_intervals <- function(row, grid, null, alt, power, level, n_boot) {
    positive <- grid$a > 0
    if (!n_boot || !any(positive) || row$design == "AR" || row$law == "normal")
        return(NULL)
    delta <- function(x) as.vector(x[positive, 1L] - x[positive, -1L, drop = FALSE])
    # Sample complete panels to preserve dependence across methods and signals.
    boot <- replicate(n_boot, {
        i <- sample.int(nrow(null), replace = TRUE)
        j <- sample.int(dim(alt)[1L], replace = TRUE)
        delta(.sim_adjust(null[i, , drop = FALSE], alt[j, , , drop = FALSE], level))
    })
    ci <- t(apply(boot, 1L, stats::quantile, probs = c(.025, .975), names = FALSE))
    idx <- rep(which(positive), times = 3L)
    data.frame(row[rep(1L, length(idx)), , drop = FALSE], grid[idx, , drop = FALSE],
               benchmark = rep(colnames(null)[-1L], each = sum(positive)),
               HR_minus_benchmark = delta(power), lower = ci[, 1L], upper = ci[, 2L],
               row.names = NULL, stringsAsFactors = FALSE)
}

.sim_case <- function(row, grid, n_null, n_eval, refs, level, lfm_draws,
                      n_boot, keep) {
    methods <- c("HR", "LFL", "PY", "LFM")
    T <- row$T
    N <- row$N
    ng <- nrow(grid)
    k <- refs$k
    B <- dim(refs$bank)[3L]
    null <- matrix(0, n_null, 4L, dimnames = list(NULL, methods))
    alt <- array(0, c(n_eval, ng, 4L), dimnames = list(NULL, NULL, methods))
    null_ls <- numeric(n_null)
    alt_ls <- matrix(0, n_eval, ng)
    failed <- logical(n_null + n_eval)
    for (i in seq_len(n_null + n_eval)) {
        panel <- .sim_panel(T, N, row$design, row$law,
                            if (i <= n_null) grid[1L, , drop = FALSE] else grid)
        Y <- panel$Y
        F <- panel$F
        shifts <- panel$shifts
        hr <- .hr_grid(Y, F, shifts, B, k, refs$hr, bank = refs$bank)
        ls <- .lfl_grid(Y, F, shifts, B, k, reference = refs$lfl)
        py <- .py_grid(Y, F, shifts)
        ss <- .lfm_grid(Y, F, shifts, lfm_draws, seed = NULL)
        failed[i] <- hr$failed
        pv <- cbind(hr$p.value, ls$p.value, py$p.value, ss$p.value)
        if (any(!is.finite(pv))) stop("Nonfinite simulated p-value.")
        if (i <= n_null) {
            null[i, ] <- pv
            null_ls[i] <- ls$statistic
        } else {
            alt[i - n_null, , ] <- pv
            alt_ls[i - n_null, ] <- ls$statistic
        }
    }
    size <- data.frame(row, draws = n_null, t(colMeans(null <= level + 1e-12)),
                       failures = sum(failed[seq_len(n_null)]), row.names = NULL)
    nominal <- matrix(colMeans(alt <= level + 1e-12), ncol = 4L)
    colnames(nominal) <- paste0("nominal_", methods)
    # Rank projected least squares by its unrounded, reversed statistic.
    # The empirical tail has ties even if all of these statistics differ.
    null[, 2L] <- -null_ls
    alt[, , 2L] <- -alt_ls
    adj <- .sim_adjust(null, alt, level)
    idx <- c(1L, seq_len(ng))
    g <- grid[idx, , drop = FALSE]
    g$pattern[2L] <- "sparse"
    power <- data.frame(row[rep(1L, length(idx)), , drop = FALSE], g,
                        draws = n_eval, adj[idx, , drop = FALSE],
                        nominal[idx, , drop = FALSE], row.names = NULL)
    intervals <- .sim_intervals(row, grid, null, alt, adj, level, n_boot)
    scores <- if (keep) list(null = null, evaluation = alt, grid = grid,
                              failed = failed)
    list(size = size, power = power, differences = intervals, scores = scores,
         evaluation_failures = sum(failed[-seq_len(n_null)]))
}

simulate_study <- function(paper = FALSE,
        designs = if (paper) paper_designs() else paper_designs()[1L, ],
        n_null = if (paper) 2000L else 20L, n_eval = if (paper) 1000L else 5L,
        B = if (paper) 1000L else 5L,
        L = if (paper) 1000000L else 100L,
        Lstar = if (paper) 49999L else 199L,
        lfl_draws = if (paper) 1000L else 99L,
        lfm_draws = if (paper) 100L else 9L,
        n_boot = if (paper) 1000L else 0L,
        signals = .04 * (0:9) / 9, level = .05, seed = 626011L,
        keep = FALSE, progress = interactive()) {
    .flag(paper, "paper")
    .flag(keep, "keep")
    .flag(progress, "progress")
    fields <- c("T", "N", "design", "law")
    if (!is.data.frame(designs) || !nrow(designs) ||
        !all(fields %in% names(designs)))
        stop("Use a nonempty data frame with T, N, design, law columns.")
    designs <- as.data.frame(designs)[, fields, drop = FALSE]
    designs$design <- as.character(designs$design)
    designs$law <- as.character(designs$law)
    for (i in seq_len(nrow(designs))) {
        d <- designs[i, ]
        .sim_design(d$T, d$N, d$design, d$law)
        if (d$T %/% 2L >= d$N) stop("Simulation requires floor(T/2) < N.")
    }
    n_null <- .int(n_null, "n_null")
    n_eval <- .int(n_eval, "n_eval")
    B <- .int(B, "B")
    L <- .int(L, "L")
    Lstar <- .int(Lstar, "Lstar")
    lfl_draws <- .int(lfl_draws, "lfl_draws")
    lfm_draws <- .int(lfm_draws, "lfm_draws")
    n_boot <- .int(n_boot, "n_boot", 0L)
    if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level <= 0 || level >= 1) stop("level must lie strictly between zero and one.")
    grid <- .sim_grid(signals)
    .with_seed(seed, {
        refs <- new.env(parent = emptyenv())
        res <- vector("list", nrow(designs))
        for (i in seq_len(nrow(designs))) {
            row <- designs[i, , drop = FALSE]
            T <- row$T
            N <- row$N
            key <- paste(T, N, sep = "_")
            if (progress)
                message(sprintf("[%d/%d] T=%d, N=%d, %s, %s",
                                i, nrow(designs), T, N, row$design, row$law))
            if (is.null(refs[[key]])) {
                k <- T %/% 2L
                bank <- array(stats::rnorm(N * k * B), c(N, k, B)) / sqrt(N)
                F <- matrix(stats::rnorm(T * 3L, .15), T, 3L)
                hr <- hr_reference(F, B, k, L, Lstar,
                                   seed = .next_seed(), random_design = TRUE)
                lfl <- lfl_reference(T, N, 3L, B, k, lfl_draws, bank = bank)
                refs[[key]] <- list(bank = bank, hr = hr, lfl = lfl, k = k)
            }
            res[[i]] <- .sim_case(row, grid, n_null, n_eval, refs[[key]],
                                  level, lfm_draws, n_boot, keep)
        }
        bind <- function(name) {
            out <- do.call(rbind, lapply(res, "[[", name))
            if (!is.null(out)) rownames(out) <- NULL
            out
        }
        list(size = bind("size"), power = bind("power"),
             differences = bind("differences"),
             evaluation_failures = vapply(res, "[[", numeric(1), "evaluation_failures"),
             scores = if (keep) lapply(res, "[[", "scores"),
             settings = list(designs = designs, n_null = n_null, n_eval = n_eval,
                 B = B, L = L, Lstar = Lstar, lfl_draws = lfl_draws,
                 lfm_draws = lfm_draws, n_boot = n_boot, signals = signals,
                 level = level, seed = seed))
    })
}
