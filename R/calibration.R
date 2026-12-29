.hr_ref <- function(d,B,k,scores,Lstar,random_design,mesh,stream,failures) {
    if (!length(scores) || any(!is.finite(scores))) stop("Invalid marginal reference.")
    structure(list(T=d$T,p=d$p,k=k,B=B,scores=sort(scores),Lstar=Lstar,
                   design=if (!random_design) d$X,random_design=random_design,
                   failures=failures,mesh=mesh,stream=stream,cache=new.env(parent=emptyenv())),
              class="hr_reference")
}
.hr_compatible <- function(d,B,k,ref) {
    if (!inherits(ref,"hr_reference") || ref$T!=d$T || ref$p!=d$p ||
        ref$B!=B || ref$k!=k)
        stop("Reference must match T, p, B and k.")
    if (!is.null(ref$design) && max(abs(ref$design-d$X))>1e-9)
        stop("The reference uses a different factor design.")
}
hr_reference <- function(F,B=1000L,k=NULL,L=1000L,Lstar=49999L,
                         seed=NULL,random_design=FALSE,mesh=100L,
                         tol=1e-6,maxit=2000L) {
    d <- .factor_design(F)
    B <- .int(B,"B")
    if (is.null(k)) k <- d$T %/% 2L
    k <- .int(k,"k",1L,d$T-d$p-2L)
    L <- .int(L,"L")
    Lstar <- .int(Lstar,"Lstar")
    mesh <- .int(mesh,"mesh")
    .flag(random_design,"random_design")
    maxit <- .hr_tol(tol,maxit)
    .with_seed(seed,{
        X <- d$X
        z <- numeric(L)
        failures <- 0L
        for (i in seq_len(L)) {
            if (random_design && (i-1L) %% 100L==0L)
                X <- .factor_design(matrix(stats::rnorm(d$T*d$p,.15),d$T,d$p))$X
            y <- matrix(stats::rnorm(d$T*k),d$T,k)
            a <- .hr_try(y,X,tol,maxit)
            z[i] <- a$statistic
            if (a$failed) failures <- failures + 1L
        }
        .hr_ref(d,B,k,z,Lstar,random_design,mesh,.next_seed(),failures)
    })
}
print.hr_reference <- function(x,...) {
    cat("HR reference for T =",x$T,", p =",x$p,", k =",x$k,", B =",x$B,"\n")
    cat("Marginal draws:",length(x$scores)," Failures:",x$failures,
        " Average draws:",x$Lstar,"\n")
    invisible(x)
}

# Cache only grid points actually requested. Regenerate the same independent
# normal stream at each point to couple the two interpolated tail estimates.
.hr_means <- function(ref,j) {
    key <- as.character(j)
    if (exists(key,envir=ref$cache,inherits=FALSE)) return(ref$cache[[key]])
    B <- ref$B
    L <- length(ref$scores)
    n <- ref$Lstar
    x <- j/ref$mesh
    batch <- max(1L,min(500L,500000L %/% B))
    ans <- .with_seed(ref$stream,{
        vals <- numeric(n)
        for (s in seq.int(1L,n,by=batch)) {
            ix <- s:min(s+batch-1,n)
            m <- length(ix)
            z <- matrix(stats::rnorm((B+1)*m),B+1L,m)
            v <- sqrt(1-x)*z[-1L,,drop=FALSE]+rep(sqrt(x)*z[1L,],each=B)
            index <- pmax(1,ceiling(stats::pnorm(v)*L))
            vals[ix] <- colMeans(matrix(ref$scores[index],B,m))
        }
        sort(vals)
    })
    ref$cache[[key]] <- ans
    ans
}
hr_pvalue <- function(statistic,rho,reference,full=FALSE) {
    if (!inherits(reference,"hr_reference")) stop("Use an hr_reference object.")
    if (!is.numeric(statistic) || !length(statistic) || any(!is.finite(statistic)))
        stop("Supply finite statistics.")
    if (!is.numeric(rho) || any(!is.finite(rho)) ||
        !(length(rho) %in% c(1L,length(statistic)))) stop("Invalid rho.")
    .flag(full,"full")
    if (full) {
        z <- reference$scores
        return((1+length(z)-findInterval(statistic,z,left.open=TRUE))/(length(z)+1))
    }
    mesh <- reference$mesh
    x <- rep_len(pmax(0,pmin(1,rho)),length(statistic))*mesh
    j <- pmin(floor(x),mesh-1L)
    ans <- numeric(length(x))
    for (i in unique(j)) {
        take <- which(j==i)
        y <- statistic[take]
        w <- x[take]-i
        rank0 <- findInterval(y,.hr_means(reference,i),left.open=TRUE)
        rank1 <- if (all(w==0)) rank0 else
            findInterval(y,.hr_means(reference,i+1),left.open=TRUE)
        ans[take] <- 1-((1-w)*rank0+w*rank1)/(reference$Lstar+1)
    }
    ans
}
