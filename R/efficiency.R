# E f(V) for a chi-square variate V, using the square root to remove
# the integrable density singularity at df = 1. A split at the mode
# keeps both tails detectable for large degrees of freedom.
.are_expect <- function(df, fun) {
    center <- sqrt(df - 1)
    h <- function(x) {
        z <- x + center
        2 * z * stats::dchisq(z^2, df) * fun(z^2)
    }
    integ <- function(a, b)
        stats::integrate(h, a, b, rel.tol = 1e-10, subdivisions = 200L)$value
    left <- if (center > 0) integ(-min(center, 20), 0) else 0
    left + integ(0, Inf)
}

alpha_are <- function(law = c("normal", "t3", "mixture"), gamma = 1/4,
                      theta = NULL, B = 1000L, c = 0.5, k = 50L, blocks = 4L,
                      rho = 0.6, eta = 0.05, beta = 0.8, mix = 0.3) {
    law <- match.arg(law)
    B <- .int(B, "B")
    k <- .int(k, "k")
    blocks <- .int(blocks, "blocks")
    if (is.null(theta)) {
        s <- 3 * 0.15^2
        theta <- (1 + 6 * s + 3 * s^2) / (1 + s)^2 - 1
    }
    pars <- list(gamma, theta, c, rho, eta, beta, mix)
    if (!all(vapply(pars, function(x) is.numeric(x) && length(x) == 1L &&
                    is.finite(x), logical(1L))))
        stop("All parameters must be finite scalars")
    if (gamma <= 0 || gamma > 1 || theta < 0 || c <= 0 || c >= 1 ||
        rho <= 0 || rho >= 1 || mix < 0 || mix > 1 ||
        eta <= 0 || beta >= 1 || beta <= eta)
        stop("Require 0 < gamma <= 1, theta >= 0, 0 < c,rho < 1, ",
             "0 <= mix <= 1 and 0 < eta < beta < 1")
    q <- 1 - c
    sh <- sqrt((1 + (B - 1) * q * gamma / (1 - c * gamma)) / B)
    if (law == "normal" || (law == "mixture" && mix %in% c(0, 1))) {
        mu <- kappa <- 1
        lfl <- sh
    } else {
        if (law == "t3") {
            avg <- function(fun) .are_expect(3, fun)
        } else {
            scale <- 1 + 24 * mix
            avg <- function(fun) (1 - mix) * fun(scale) + mix * fun(scale / 25)
        }
        mu <- avg(sqrt)
        r <- avg(identity) / mu^2 - 1
        kappa <- mu^2 * (1 + c * r)^2 / (1 + c^2 * r)
        # Solve in log scale, with a bracket expanded if necessary.
        objective <- function(x) avg(function(y) exp(x) / (exp(x) + y)) - c
        dc <- exp(stats::uniroot(objective, log(c / q) + c(-8, 8),
                                 extendInt = "upX", tol = 1e-11)$root)
        ec <- avg(function(y) dc * y / (dc + y)^2)
        kls <- dc * q^1.5 / sqrt(c * ec)
        vls <- (1 + (B - 1) * ec * gamma / (c - (c - ec) * gamma)) / B +
            max(0, c * q - ec) * theta / (2 * ec)
        lfl <- kappa / kls * sqrt(vls)
    }
    r2 <- function(x) 1 - rho + rho * x / blocks
    lambda <- rho / blocks^2 * .are_expect(blocks, function(x) x / r2(x))
    b <- mu * .are_expect(blocks, function(x) 1 / sqrt(r2(x)))
    dl <- -diff(stats::qchisq(c(eta, beta), blocks, lower.tail = FALSE))
    dz <- -diff(stats::qnorm(c(eta, beta), lower.tail = FALSE))
    fac <- kappa * sqrt(q * k) * dl / (sqrt(2) * (1 - rho) * sh * dz)
    stats::setNames(unname(c(lfl / sh, fac * rho / blocks, fac * lambda / b^2)),
                    c("LFL", "PY", "LFM"))
}
