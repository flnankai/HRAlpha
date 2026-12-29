.int <- function(x, what, lo = 1L, hi = .Machine$integer.max) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < lo || x > hi || x != floor(x))
        stop(what, " must be a whole number in [", lo, ", ", hi, "].", call. = FALSE)
    as.integer(x)
}
.flag <- function(x, what) {
    if (!is.logical(x) || length(x) != 1L || is.na(x))
        stop(what, " must be TRUE or FALSE.", call. = FALSE)
    x
}
.numeric_matrix <- function(x, name) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.matrix(x) || !is.numeric(x) || !all(is.finite(x)))
        stop(name, " must be a finite numeric matrix or data frame.", call. = FALSE)
    storage.mode(x) <- "double"
    x
}
.factor_design <- function(F) {
    F <- .numeric_matrix(F, "F")
    T <- nrow(F)
    p <- ncol(F)
    if (T <= p+2L) stop("Need T > p + 2.")
    if (p) {
        decomp <- qr(F)
        if (decomp$rank < p) stop("F must have full column rank.")
        Q <- qr.Q(decomp)
        h <- 1 - as.vector(Q %*% colSums(Q))
    } else {
        Q <- F
        h <- rep(1, T)
    }
    H <- sum(h*h)
    if (H <= T * .Machine$double.eps * 100)
        stop("Remove the intercept column or any equivalent combination from F.")
    list(F = F, T = T, p = p, X = cbind(h / sqrt(H), Q), H = H)
}
.check_data <- function(Y,F) {
    Y <- .numeric_matrix(Y, "Y")
    if (ncol(Y) < 1L) stop("At least one asset is required.")
    if (is.null(F)) F <- matrix(numeric(), nrow(Y), 0L)
    d <- .factor_design(F)
    if (d$T != nrow(Y)) stop("Y and F must have the same number of rows.")
    c(list(Y = Y, N = ncol(Y)), d)
}
.with_seed <- function(seed, expr) {
    if (is.null(seed)) return(force(expr))
    seed <- .int(seed,"seed",0L)
    have <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (have) old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
        if (have) assign(".Random.seed", old, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
            rm(".Random.seed", envir = .GlobalEnv)
    })
    set.seed(seed)
    force(expr)
}
.next_seed <- function() sample.int(.Machine$integer.max,1L)
.ext <- function(path) system.file("extdata",path,package="HRAlpha",mustWork=TRUE)
