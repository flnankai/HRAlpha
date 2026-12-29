library(HRAlpha)
z <- alpha_data()
p <- refit_empirical()
stopifnot(identical(dim(z$Y),c(360L,75L)),z$dates[1L]==199611,z$dates[360]==202610,
          all(p$reject),all(!p$failed),max(abs(p$statistic/c(11.426423541043558,
              228.7233988076626,3.5034302749259187,8.534888292386194)-1))<1e-9,
          max(abs(p$p.value/unlist(paper_results()$full)-1))<1e-9)
a <- simulation_draws(18)
stopifnot(all(colMeans(a$null$reject)==unlist(paper_results()$size[18,c("HR","LFL","PY","LFM")])))
f <- original_code(tempfile())
stopifnot(length(f)>=50L,all(file.exists(f)))
i <- 1:62
roll <- rolling_alpha(z$Y[i,],z$F[i,],60L,z$dates[i],3L,20L,49L,9L,3L,seed=8L)
stopifnot(nrow(roll$windows)==3L,all(roll$windows$k==28),
          all(roll$windows$first==z$dates[1:3]),all(roll$windows$last==z$dates[60:62]))
