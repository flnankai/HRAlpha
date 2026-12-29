.ex_methods <- c("HR", "LFL", "PY", "LFM")

.ex_open <- function(id, mode = "rb") {
    path <- system.file("extdata", paste0("exhibits-", id, ".xz"),
                        package = "HRAlpha", mustWork = TRUE)
    xzfile(path, open = mode)
}

.ex_panel <- function(rec) {
    # The low 12 bits preserve the ordering against every null score.
    # The next bit is the nominal rejection decision for that draw.
    code <- matrix(rec[-(1:6)], ncol = 4L, dimnames = list(NULL, .ex_methods))
    null <- seq_len(2000L)
    nominal <- code >= 4096L
    ranks <- code %% 4096L
    info <- data.frame(T = rec[1], N = rec[2], design = c("AR","CS","BK")[1L + rec[3]],
                       law = c("normal","t3","mixture")[match(rec[4], c(0,1,30))],
                       stringsAsFactors = FALSE)
    size <- data.frame(info, draws = 2000L, t(colMeans(nominal[null, ])),
                       failures = rec[5])
    adjusted <- unadjusted <- matrix(0, 19L, 4L)
    for (i in seq_len(4L)) {
        z <- ranks[null, i]
        crit <- sort.int(z, partial = 101L)[101L]
        weight <- (100 - sum(z < crit)) / sum(z == crit)
        y <- matrix(ranks[-null, i], 1000L)
        adjusted[, i] <- colMeans((y < crit) + weight * (y == crit))
        unadjusted[, i] <- colMeans(matrix(nominal[-null, i], 1000L))
    }
    colnames(adjusted) <- .ex_methods
    colnames(unadjusted) <- paste0("nominal_", .ex_methods)
    # The two alternatives share one realized zero-signal panel.
    j <- c(1L, seq_len(19L))
    power <- data.frame(info, pattern = c("dense", "sparse", rep(c("dense","sparse"), each=9L)),
                        a = c(0, 0, rep(.04 * (1:9 / 9), 2L)), draws = 1000L,
                        adjusted[j, ], unadjusted[j, ], stringsAsFactors = FALSE)
    list(size = size, power = power)
}

.ex_reference <- function(id) {
    f <- .ex_open(paste0(id, ".csv"), "rt")
    on.exit(close(f))
    utils::read.csv(f, stringsAsFactors = FALSE)
}

.ex_validate <- function(out) {
    ref <- .ex_reference("targets")
    dif <- .ex_reference("differences")
    dif$benchmark <- c(RP = "LFL", PY = "PY", SS = "LFM")[dif$benchmark]
    dif$law <- c("normal","t3","mixture")[match(dif$law, c(0,1,30))]
    dif$cov <- NULL
    key <- function(d) paste(d$T, d$N, d$design, d$law, d$pattern, round(d$a, 12))
    pos <- match(key(dif), key(out$power))
    col <- match(dif$benchmark, .ex_methods)
    stopifnot(!anyNA(pos), !anyNA(col), nrow(dif)==432L, all(dif$lower <= dif$upper))
    point <- out$power$HR[pos] - as.matrix(out$power[.ex_methods])[cbind(pos, col)]
    compare <- function(test, observed, expected) {
        stopifnot(length(observed) == length(expected))
        error <- abs(observed - expected)
        tol <- if (test == "full") 1e-10 * abs(expected) else 1e-12
        data.frame(test = test, values = length(error), max_abs_error = max(error),
                   passed = isTRUE(all(error <= tol)), stringsAsFactors = FALSE)
    }
    tests <- lapply(c("size", "power", "nominal", "full", "rolling", "windows"),
                    function(test) {
                        obs <- if (test == "nominal") out$power[paste0("nominal_", .ex_methods)]
                               else out[[test]][.ex_methods]
                        compare(test, as.matrix(obs), as.matrix(ref[ref$check == test, .ex_methods]))
                    })
    check <- compare("differences", point, dif$HR_minus_benchmark)
    dif$HR_minus_benchmark <- point
    out$differences <- dif
    out$checks <- rbind(do.call(rbind, tests), check)
    out
}

paper_results <- function() {
    ranks <- .ex_open("ranks.bin")
    on.exit(close(ranks))
    ref <- .ex_open("calibration.bin")
    on.exit(close(ref), add = TRUE)
    dat <- .ex_open("windows.csv", "rt")
    on.exit(close(dat), add = TRUE)
    n <- 18L * (6L + 4L * 21000L)
    x <- readBin(ranks, integer(), n = n, size = 2L, endian = "little")
    v <- readBin(ref, double(), n = 17004L, size = 8L, endian = "little")
    win <- utils::read.csv(dat, stringsAsFactors = FALSE)
    stopifnot(length(x) == n, length(v) == 17004L, nrow(win) == 1897L)
    panels <- lapply(asplit(matrix(x, ncol = 18L), 2L), .ex_panel)
    stack <- function(id) {
        z <- do.call(rbind, lapply(panels, "[[", id))
        rownames(z) <- NULL
        z
    }
    full <- data.frame(HR = (1 + sum(v[5:10004] >= v[1])) / 10001,
                       LFL = stats::pf(v[2] * 283 / (75 * 360), 75, 283, lower.tail = FALSE),
                       PY = stats::pnorm(v[3], lower.tail = FALSE),
                       LFM = stats::pnorm(v[4], lower.tail = FALSE))
    h <- pmin(1, pmax(0, win$rho)) * 100
    delta <- h - pmin(99, floor(h))
    win$HR <- 1 - ((1 - delta) * win$rank0 + delta * win$rank1) / 50000
    win$LFL <- NA_real_
    w <- seq.int(60L, 120L, 10L)
    for (j in seq_along(w)) {
        i <- win$T == w[j]
        r <- v[10004L + (j - 1L) * 1000L + seq_len(1000L)]
        stopifnot(sum(i) == 361L - w[j], all(win$k[i] == w[j] / 2L - 2L))
        win$LFL[i] <- (1000L - findInterval(win$LFL_stat[i], sort(r))) / 1000L
    }
    win <- win[c("first", "last", "T", "N", "p", "k", .ex_methods)]
    rates <- t(vapply(w, function(k) colMeans(win[win$T == k, .ex_methods] <= .05),
                      stats::setNames(numeric(4L), .ex_methods)))
    .ex_validate(list(size = stack("size"), power = stack("power"), full = full,
         rolling = data.frame(months = w, rates), windows = win))
}

plot_power <- function(power = paper_results()$power, T = 80L,
                       pattern = c("dense", "sparse"), nominal = FALSE) {
    pattern <- match.arg(pattern)
    if (is.list(power) && !is.data.frame(power)) power <- power[["power"]]
    cols <- if (isTRUE(nominal)) paste0("nominal_", .ex_methods) else .ex_methods
    need <- c("T", "N", "design", "law", "pattern", "a", cols)
    if (!is.data.frame(power) || !all(need %in% names(power)))
        stop("Supply a power data frame with columns ", paste(need, collapse = ", "))
    if (length(T) != 1L || !is.numeric(T) || !is.finite(T) ||
        !is.logical(nominal) || length(nominal) != 1L || is.na(nominal))
        stop("Use one sample length and a logical nominal flag.")
    d <- power[which(power$T == T & power$pattern == pattern), need, drop=FALSE]
    if (!nrow(d)) stop("No data for this sample length and pattern.")
    if (anyNA(d) || length(unique(d$N)) != 1L ||
        !all(vapply(d[c("a", cols)], is.numeric, logical(1L))) ||
        any(!is.finite(d$a)) || any(d$a < 0) || any(d[cols] < 0 | d[cols] > 1))
        stop("Supply one asset count, nonnegative signals and finite probabilities.")
    d$law <- tolower(as.character(d$law))
    d$law[d$law == "0"] <- "normal"
    d$law[d$law == "1"] <- "t3"
    d$law[d$law == "30"] <- "mixture"
    d$design <- toupper(as.character(d$design))
    laws <- intersect(c("normal", "t3", "mixture"), d$law)
    designs <- intersect(c("AR", "CS", "BK"), d$design)
    if (!all(d$law %in% laws) || !all(d$design %in% designs) ||
        anyDuplicated(d[c("design", "law", "a")]))
        stop("Check design names, innovation laws or duplicate signal levels.")
    nr <- length(laws)
    nc <- length(designs)
    old <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old))
    graphics::par(mfrow=c(nr, nc), oma=c(3, 4.5, 5.5, 1.3),
                         mar=c(.9, .95, .65, .95), mgp=c(1.8,.35,0),
                         tcl=-.25, las=1, cex=1, family="sans")
    colors <- c("#005B98", "#C04514", "#007A62", "#714A90")
    marks <- c(21, 22, 24, 23)
    fill <- c(colors[1], rep("white", 3))
    types <- c("solid", "42", "5212", "12")
    captions <- c(normal = "Normal", t3 = "Student t (3)", mixture = "Mixture")
    xmax <- max(d$a)
    if (xmax == 0) xmax <- .04
    xt <- seq(0, xmax, length.out=5L)
    xl <- c("0", sub("^0[.]", ".", format(xt[-1L], trim=TRUE)))
    for (i in seq_len(nr)) for (j in seq_len(nc)) {
        p <- d[d$design == designs[j] & d$law == laws[i], , drop = FALSE]
        p <- p[order(p$a), , drop = FALSE]
        graphics::plot.new()
        graphics::plot.window(xlim=c(0,xmax), ylim=c(0,100), xaxs="i", yaxs="i")
        ticks <- seq(0, 100, 25)
        graphics::abline(h=ticks, col="#D9DFE2", lwd=.75)
        graphics::abline(h=5, col="#8C9CA5", lty=2, lwd=.8)
        graphics::axis(1, at=xt, labels=if (i == nr) xl else FALSE,
                       col="#687886", cex.axis=.86)
        graphics::axis(2, at=ticks, labels=j==1L, col="#687886", cex.axis=.86)
        if (i == 1L) graphics::mtext(designs[j], side=3, line=.3, font=2)
        if (j == 1L)
            graphics::mtext(captions[laws[i]], side=2, line=2.15, las=0, font=2)
        if (!nrow(p)) graphics::text(xmax/2, 50, "No data", col="#697988")
        for (k in 4:1) {
            y <- 100 * p[[cols[k]]]
            graphics::lines(p$a, y, lty=types[k], col=colors[k], lwd=1.65)
            graphics::points(p$a, y, pch=marks[k], bg=fill[k], col=colors[k],
                             cex=.82, lwd=1.05, xpd=NA)
        }
    }
    graphics::mtext("Root mean square of pricing errors, a", side=1, outer=TRUE, line=1.1)
    graphics::mtext(if (nominal) "Nominal power (%)" else "Size-adjusted power (%)",
                    side=2, outer=TRUE, las=0, line=3.2)
    signal <- if (pattern == "dense") "Dense within-group contrasts" else "Eight nonzero pricing errors"
    graphics::mtext(sprintf("%s     T = %d, N = %d", signal, T, d$N[1]),
                    side=3, outer=TRUE, line=3.65, font=2, cex=1.1)
    x <- graphics::grconvertX(.5, from="ndc", to="user")
    y <- graphics::grconvertY(1 - 2.75 * graphics::par("csi") / graphics::par("din")[2L],
                              from="ndc", to="user")
    graphics::legend(x, y, legend=.ex_methods, col=colors, pt.bg=fill, lty=types, lwd=1.6,
                     pch=marks, horiz=TRUE, xjust=.5, yjust=.5, bty="n", xpd=NA)
    invisible(d)
}

.ex_plot_file <- function(path, data, len, alt) {
    grDevices::pdf(path, width=8.4, height=8.6, useDingbats=FALSE,
                   title=sprintf("Power curves, %s, T = %d", alt, len))
    on.exit(grDevices::dev.off())
    plot_power(data, len, alt)
}

reproduce_paper <- function(outdir, overwrite = FALSE) {
    if (!is.character(outdir) || length(outdir) != 1L || is.na(outdir) || !nzchar(outdir))
        stop("Choose one output directory.")
    if (!dir.exists(outdir) && !dir.create(outdir, recursive=TRUE))
        stop("Could not create output directory.")
    result <- paper_results()
    panels <- expand.grid(T=c(80L,100L), pattern=c("dense","sparse"), stringsAsFactors=FALSE)
    csv <- names(result)
    csv[csv == "checks"] <- "validation"
    paths <- file.path(outdir, c(paste0(csv, ".csv"),
                               paste0(panels$pattern, panels$T, ".pdf")))
    if (!isTRUE(overwrite) && any(file.exists(paths)))
        stop("Output files already exist. Use a different directory or overwrite = TRUE.")
    for (i in seq_along(result)) utils::write.csv(result[[i]], paths[i], row.names=FALSE)
    for (j in seq_len(nrow(panels)))
        .ex_plot_file(paths[length(result) + j], result$power, panels$T[j], panels$pattern[j])
    result$files <- paths
    invisible(result)
}
