# The package data keep the percentage-point units of the French files.
.panel_read <- function(path,kind,n) {
    f <- gzfile(.ext(path),"rb")
    on.exit(close(f))
    z <- readBin(f,kind,n=n,endian="little")
    stopifnot(length(z)==n)
    z
}
alpha_data <- function() {
    z <- matrix(.panel_read("panel.bin.gz", double(),360L*82L),360L,byrow=TRUE)
    Y <- z[,8:82]
    colnames(Y) <- paste0(rep(c("BM","VAR","RESVAR"),each=25L),"_",
                         rep(sprintf("%02d",1:25),3L))
    F <- z[,2:3]
    colnames(F) <- c("Mkt-RF","SMB")
    dates <- as.integer(z[,1L])
    rownames(Y) <- rownames(F) <- as.character(dates)
    list(dates=dates, Y=Y, F=F, RF=z[,7L], returns=Y+z[,7L])
}
.full_signs <- function() {
    bits <- .panel_read("signs.bin.gz", raw(), 337500L)
    s <- as.integer(as.vector(matrix(rawToBits(bits),8L)[8:1,,drop=FALSE]))
    aperm(array(2*s-1,c(75,360,100)), c(2,1,3))
}
.level <- function(level) {
    if (!is.numeric(level) || length(level)!=1L || !is.finite(level) ||
        level<=0 || level>=1) stop("level must lie strictly between zero and one.")
    level
}
.comparison <- function(hr,lfl,py,lfm,level) {
    a <- list(HR=hr,LFL=lfl,PY=py,LFM=lfm)
    stat <- vapply(a,function(x) unname(x$statistic),numeric(1L))
    pv <- vapply(a,function(x) unname(x$p.value),numeric(1L))
    data.frame(method=names(a),statistic=stat,p.value=pv,reject=pv<=level,
               failed=c(hr$failed,FALSE,FALSE,FALSE),row.names=NULL)
}
refit_empirical <- function() {
    d <- alpha_data()
    ref <- .hr_ref(.factor_design(d$F),1000L,75L,
                   .panel_read("ref.bin.gz",double(),10000L),
                   49999L,FALSE,100L,284971L,0L)
    .comparison(hr_test(d$Y,d$F,reference=ref,tol=1e-10),
                lfl_test(d$Y,d$F),py_test(d$Y,d$F),
                lfm_test(d$Y,d$F,signs=.full_signs()),.05)
}
compare_tests <- function(Y,F,B=1000L,k=NULL,k_lfl=NULL,L=1000L,
                          Lstar=49999L,lfl_draws=1000L,lfm_draws=100L,
                          seed=NULL,level=.05) {
    d <- .check_data(Y,F)
    .level(level)
    B <- .int(B,"B")
    k <- .hr_k(d,k)
    if (is.null(k_lfl)) k_lfl <- min(d$N,d$T%/%2L)
    lfl_draws <- .int(lfl_draws,"lfl_draws")
    .with_seed(seed,{
        bank <- .hr_bank(d$N,k,B)
        h <- hr_test(Y,F,B,k,L=L,Lstar=Lstar,bank=bank)
        a <- lfl_test(Y,F,B,k_lfl,draws=lfl_draws,bank=if(k==k_lfl) bank)
        .comparison(h,a,py_test(Y,F),lfm_test(Y,F,reps=lfm_draws),level)
    })
}
rolling_alpha <- function(Y,F,widths=seq.int(60L,120L,10L),dates=NULL,
                          B=1000L,L=100000L,Lstar=49999L,lfl_draws=1000L,
                          lfm_draws=100L,seed=NULL,level=.05,progress=interactive()) {
    d <- .check_data(Y,F)
    .level(level)
    .flag(progress,"progress")
    if (is.null(dates)) dates <- seq_len(d$T)
    if (length(dates)!=d$T || anyNA(dates) || anyDuplicated(dates))
        stop("Provide one unique date per row.")
    if (!length(widths) || anyDuplicated(widths)) stop("Use distinct window widths.")
    widths <- vapply(widths,.int,integer(1L),what="width",lo=d$p+6L,hi=d$T)
    B <- .int(B,"B")
    lfl_draws <- .int(lfl_draws,"lfl_draws")
    .with_seed(seed,{
        one <- function(w) {
            starts <- seq_len(d$T-w+1L)
            rows <- function(i) i-1L+seq_len(w)
            if (progress) message("Window length ",w," (",length(starts)," fits)")
            k <- min(d$N,w%/%2L-d$p)
            kls <- min(d$N,w%/%2L)
            if (k<1L) stop("Increase the width so floor(width/2) exceeds p.")
            bank <- .hr_bank(d$N,k,B)
            hr <- hr_reference(d$F[rows(1L),,drop=FALSE],B,k,L,Lstar,
                               random_design=TRUE, maxit=10000L)
            ls <- lfl_reference(w,d$N,d$p,B,kls,lfl_draws,bank=if (k==kls) bank)
            result <- lapply(starts,function(i) {
                sub <- rows(i)
                y <- d$Y[sub,,drop=FALSE]
                f <- d$F[sub,,drop=FALSE]
                a <- hr_test(y,f,reference=hr,bank=bank,maxit=10000L)
                data.frame(first=dates[sub[1L]],last=dates[sub[w]],T=w,k=k,
                           HR=a$p.value,LFL=lfl_test(y,f,reference=ls)$p.value,
                           PY=py_test(y,f)$p.value,LFM=lfm_test(y,f,lfm_draws)$p.value,
                           failed=a$failed)
            })
            do.call(rbind,result)
        }
        out <- lapply(widths,one)
        rates <- do.call(rbind,lapply(out,function(x)
            data.frame(months=x$T[1L],k=x$k[1L],
                       t(colMeans(x[c("HR","LFL","PY","LFM")] <= level)),
                       failures=sum(x$failed))))
        list(rolling=rates,windows=do.call(rbind,out))
    })
}
