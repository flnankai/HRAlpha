original_code <- function(outdir) {
    if (!is.character(outdir) || length(outdir)!=1L || is.na(outdir) || !nzchar(outdir))
        stop("Supply a new directory name.")
    if (file.exists(outdir)) stop("Choose a new directory.")
    if (!dir.create(outdir, recursive=TRUE)) stop("Cannot create the output directory.")
    paths <- utils::unzip(.ext("source.zip"),exdir=outdir)
    if (!length(paths) || !all(file.exists(paths))) stop("Incomplete extraction.")
    invisible(paths)
}
simulation_draws <- function(case=1L) {
    case <- .int(case,"case",1L,18L)
    f <- .ex_open("ranks.bin")
    on.exit(close(f))
    n <- 6L + 4L*21000L
    x <- readBin(f,integer(),n=n*case,size=2L,endian="little")
    rec <- x[(case-1L)*n+seq_len(n)]
    v <- matrix(rec[-(1:6)],ncol=4L,dimnames=list(NULL,.ex_methods))
    data <- function(code) {
        list(below=(code %% 4096L) %/% 2L,tied=code %% 2L==1L,
             reject=code>=4096L)
    }
    idx <- seq_len(2000L)
    ev <- array(v[-idx,],c(1000L,19L,4L),dimnames=list(NULL,NULL,.ex_methods))
    list(design=paper_designs()[case,], grid=.sim_grid(.04*(0:9)/9),
         null=data(v[idx,]),evaluation=data(ev),
         failed=c(null=rec[5],evaluation=rec[6]))
}
