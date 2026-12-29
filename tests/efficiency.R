library(HRAlpha)
tol <- 1e-7
stopifnot(max(abs(alpha_are() - c(1, 11.025803786, 8.742435184))) < tol,
          max(abs(alpha_are("t3") - c(1.246549475, 31.880590826, 9.926780265))) < tol,
          max(abs(alpha_are("mixture") - c(1.269200638, 61.502224463, 10.296080954))) < tol)
for (law in c("normal", "t3", "mixture")) {
    a <- alpha_are(law, blocks = 1)
    b <- alpha_are(law, blocks = 1, k = 200)
    stopifnot(max(abs(b / a - c(1, 2, 2))) < tol)
}
one <- vapply(c(.1, .3, .5), function(p)
    alpha_are("mixture", B = 1, theta = 0, mix = p)[1], numeric(1))
stopifnot(max(abs(one - c(1.038, 1.209, 1.804))) < .000501)
