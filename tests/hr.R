library(HRAlpha)
d <- simulate_panel(T=40,N=48,seed=356)
Y <- d$Y
F <- d$F
k <- 12L
B <- 5L
set.seed(39)
a <- array(rnorm(48*k*B), c(48,k,B))
pre <- .Random.seed
ref <- hr_reference(F,B,k,L=50,Lstar=300,seed=51)
fit <- hr_test(Y,F,reference=ref,bank=a,details=TRUE)
stopifnot(identical(pre,.Random.seed),!fit$failed)
r <- lapply(seq_len(B),function(i) hr_fit(Y%*%a[,,i],F))
P <- lapply(r,"[[","projector")
dimres <- nrow(Y)-ncol(F)-1L
ov <- combn(B,2,function(j)
    (sum(P[[j[1]]]*P[[j[2]]])-k*k/dimres)/(k-k*k/dimres))
z <- fit$projections
stopifnot(abs(mean(ov)-fit$rho)<1e-12,abs(fit$statistic-sum(z$W-z$M)/sum(z$S))<1e-11,
          max(abs(diag(P[[1]])-k/40))<1e-6, max(abs(P[[1]]%*%P[[1]]-P[[1]]))<1e-9)
fit2 <- hr_test(Y+F%*%matrix(rnorm(ncol(F)*ncol(Y)),ncol(F)),F,reference=ref,bank=a)
stopifnot(abs(fit2$statistic-fit$statistic)<1e-8,abs(fit2$p.value-fit$p.value)<1e-8)
u <- hr_fit(Y[,1:k],F)
v <- hr_fit(Y[,1:k]%*%diag(seq(0.5,2,length.out=k)),F)
stopifnot(abs(u$statistic-v$statistic)<1e-8,abs(sum(diag(u$shape))-k)<1e-9)
q <- hr_test(Y[,1:k],F,reference=ref)
stopifnot(abs(q$statistic-u$statistic)<1e-10,q$p.value==(1+sum(ref$scores>=u$statistic))/51)
ref$scores[] <- 0
ref$cache <- new.env()
stopifnot(all(hr_pvalue(c(-1,0,1),0.155,ref)==c(1,1,1-300/301)),
          hr_pvalue(0,0,ref,full=TRUE)==1)
b <- a
b[,,2] <- 0
f <- hr_test(Y,F,reference=ref,bank=b)
stopifnot(f$failed,f$index==2L,f$p.value==1,f$statistic==0)
stopifnot(inherits(try(hr_fit(Y[,1:2],cbind(1,F)),silent=TRUE),"try-error"),
          inherits(try(hr_test(Y,F+1,reference=ref),silent=TRUE),"try-error"))
tiny <- hr_test(Y,F,B=3L,L=10L,Lstar=45L,seed=99L,maxit=1L,tol=1e-12)
stopifnot(tiny$failed,tiny$p.value==1)
