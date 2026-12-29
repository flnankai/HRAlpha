# Orthogonalized regression. The first coefficient estimates sqrt(H) * alpha.
.hr_tol <- function(tol, maxit) {
    if (!is.numeric(tol) || length(tol)!=1L || !is.finite(tol) || tol<=0 || tol>=1)
        stop("tol must belong to (0, 1).")
    .int(maxit, "maxit")
}
.hr_k <- function(d,k) {
    if (is.null(k)) k <- min(d$N, d$T %/% 2L)
    .int(k,"k",1L,min(d$N, d$T - d$p - 2L))
}
.hr_bank <- function(N,k,B) {
    if (k == N) return(NULL)
    array(stats::rnorm(as.double(N)*k*B,sd=1/sqrt(N)), c(N,k,B))
}
.hr_failed <- function(reason, i=0L, err=Inf)
    list(failed=TRUE, reason=reason, iterations=i, error=err,
         W=0, M=0, S=1, statistic=0)

.hr_fit <- function(y, X, tol, maxit) {
    T <- nrow(y)
    k <- ncol(y)
    c <- k/T
    q <- 1-c
    lev <- 1-rowSums(X*X)
    if (min(lev)<=c) return(.hr_failed("design leverage"))
    e <- y-X %*% crossprod(X,y)
    R <- chol(crossprod(e))
    z <- backsolve(R,t(e),transpose=TRUE)
    l <- colSums(z*z)
    if (any(l<=0 | l>=lev)) return(.hr_failed("singular deleted residuals"))
    w <- sqrt(lev*(lev-l)/l)
    for (i in seq_len(maxit)) {
        w <- w/mean(w)
        wx <- X*w
        A <- crossprod(X,wx)
        beta <- solve(A,crossprod(wx,y))
        e <- (y-X %*% beta)*w
        R <- chol(crossprod(e))
        z <- backsolve(R,t(e),transpose=TRUE)
        l <- colSums(z*z)
        err <- max(abs(l-c))/c
        if (!is.finite(err)) return(.hr_failed("nonfinite residuals", i))
        if (err < tol) break
        if (i == maxit) return(.hr_failed("iteration limit",i,err))
        w <- w*exp((c-l)/(2*c*q))
    }
    V <- crossprod(wx)
    cv <- mean(w*w)-1
    W <- T*sum(backsolve(R,beta[1L,],transpose=TRUE)^2)
    M <- (k/q)*solve(q*crossprod(A)+c*V)[1L,1L]
    S <- sqrt(2*k/q^3)*(1+c*c*cv)/(1+c*cv)^2
    if (!all(is.finite(c(W,M,S))) || S<=0) return(.hr_failed("invalid score",i,err))
    list(failed=FALSE,iterations=i,error=err,W=W,M=M,S=S,statistic=(W-M)/S,
         beta=beta,R=R,z=z,weights=w)
}
.hr_try <- function(y,X,tol,maxit) {
    tryCatch(.hr_fit(y,X,tol,maxit),
             error=function(e) .hr_failed(conditionMessage(e)))
}
hr_fit <- function(Y, F=NULL, tol=1e-6, maxit=2000L) {
    d <- .check_data(Y,F)
    k <- .hr_k(d,d$N)
    maxit <- .hr_tol(tol,maxit)
    u <- .hr_try(d$Y,d$X,tol,maxit)
    if (u$failed) return(u)
    u$alpha <- u$beta[1,]/sqrt(d$H)
    u$shape <- crossprod(u$R)*(k/sum(u$R^2))
    u$projector <- crossprod(u$z)
    u[c("R","z")] <- NULL
    u
}

.hr_score <- function(d,shifts,B,k,bank,tol,maxit,details=FALSE) {
    T <- d$T
    full <- k == d$N
    m <- if (full) 1L else B
    if (!is.null(bank)) {
        if (!is.numeric(bank) || !identical(dim(bank),as.integer(c(d$N,k,B))) ||
            any(!is.finite(bank))) stop("bank must have dimensions N by k by B.")
    } else if (!full) bank <- .hr_bank(d$N,k,B)
    shifted <- any(shifts != 0)
    W <- numeric(nrow(shifts))
    M <- S <- 0
    total <- matrix(0,T,T)
    it <- integer(m)
    err <- numeric(m)
    if (details) scores <- matrix(NA_real_,m,3L,dimnames=list(NULL,c("W","M","S")))
    for (j in seq_len(m)) {
        if (!full) P <- matrix(bank[,,j],d$N,k)
        y <- if (full) d$Y else d$Y %*% P
        a <- .hr_try(y,d$X,tol,maxit)
        if (a$failed) {
            a$index <- j
            a$rho <- a$xi <- 0
            a$W <- a$statistic <- numeric(nrow(shifts))
            return(a)
        }
        if (shifted) {
            s <- if (full) shifts else shifts %*% P
            b <- t(s)*sqrt(d$H)+a$beta[1L,]
            W <- W+T*colSums(backsolve(a$R,b,transpose=TRUE)^2)
        } else W <- W+a$W
        M <- M+a$M
        S <- S+a$S
        if (m>1L) total <- total+crossprod(a$z)
        it[j] <- a$iterations
        err[j] <- a$error
        if (details) scores[j,] <- c(a$W,a$M,a$S)
    }
    n <- T-d$p-1L
    rho <- if (B==1L) 0 else if (full) 1 else
        ((sum(total*total)-m*k)/(m*(m-1))-k*k/n)/(k-k*k/n)
    list(statistic=(W-M)/S, W=W/m, M=M/m, S=S/m, failed=FALSE,
         rho=rho, xi=min(1,max(0,rho)), iterations=max(it), error=max(err),
         projections=if (details) data.frame(scores,iterations=it,error=err))
}

.hr_grid <- function(Y,F,shifts,B,k,reference,seed=NULL,bank=NULL,
                     tol=1e-6,maxit=2000L,details=FALSE) {
    d <- .check_data(Y,F)
    B <- .int(B,"B")
    k <- .hr_k(d,k)
    maxit <- .hr_tol(tol,maxit)
    .hr_compatible(d,B,k,reference)
    r <- .with_seed(seed,.hr_score(d,shifts,B,k,bank,tol,maxit,details))
    r$p.value <- if (r$failed) rep(1,nrow(shifts)) else
        hr_pvalue(r$statistic, r$xi, reference, full=k==d$N)
    r
}
hr_test <- function(Y,F=NULL,B=1000L,k=NULL,reference=NULL,L=1000L,
                    Lstar=49999L,seed=NULL,bank=NULL,tol=1e-6,
                    maxit=2000L,details=FALSE) {
    d <- .check_data(Y,F)
    if (!is.null(reference) && inherits(reference,"hr_reference")) {
        if (missing(B)) B <- reference$B
        if (is.null(k)) k <- reference$k
    }
    B <- .int(B,"B")
    k <- .hr_k(d,k)
    maxit <- .hr_tol(tol,maxit)
    .flag(details,"details")
    if (!is.null(reference)) .hr_compatible(d,B,k,reference)
    a <- .with_seed(seed,{
        zz <- .hr_score(d,matrix(0,1L,d$N),B,k,bank,tol,maxit,details)
        if (!zz$failed) {
            ref <- if (is.null(reference))
                hr_reference(d$F,B,k,L,Lstar,tol=tol,maxit=maxit) else reference
            zz$p.value <- hr_pvalue(zz$statistic,zz$xi,ref,full=k==d$N)
            zz$L <- length(ref$scores)
            zz$Lstar <- if (k==d$N) 0L else ref$Lstar
            if (details) zz$reference <- ref
        } else zz$p.value <- 1
        zz
    })
    a$method <- "Calibrated projected Hettmansperger-Randles alpha test"
    a$data.name <- sprintf("%d dates, %d assets and %d factors",d$T,d$N,d$p)
    a$statistic <- c(HR=unname(a$statistic))
    a$parameter <- c(k=k,B=B)
    a$alternative <- "at least one nonzero intercept"
    a$B <- B
    a$k <- k
    if (a$failed) a$method <- paste0(a$method," (fit failed at ",a$index,": ",a$reason,")")
    class(a) <- "htest"
    a
}
