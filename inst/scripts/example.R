library(HRAlpha)
# A small illustration for new data. Use larger reference samples for inference.
d <- simulate_panel(T=40, N=48, design="CS", law="t3",seed=6)
fit <- hr_test(d$Y,d$F,B=20,k=16,L=100,Lstar=499,seed=41,details=TRUE)
print(fit)
print(head(fit$projections))
print(compare_tests(d$Y,d$F,B=20,k=16,k_lfl=16,L=100,Lstar=499,
                    lfl_draws=49,lfm_draws=10,seed=41))
print(alpha_are("t3"))
