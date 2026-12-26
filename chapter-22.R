library(cmdstanr)
library(posterior)
d <- read.csv('capstone-binary.csv')
m <- cmdstan_model('chapter-22.stan')
for (a in c(.5,1)) {
 fit <- m$sample(data=list(K=nrow(d),nt=d$nt,nc=d$nc,et=d$et,ec=d$ec,tau_scale=a),chains=4,parallel_chains=4,iter_warmup=2000,iter_sampling=2000,seed=202622,adapt_delta=.95)
 print(fit$summary(c('mu','tau','OR')))
 print(fit$diagnostic_summary())
 draws <- as_draws_df(fit$draws('mu'))
 print(mean(draws$mu<0))
 print(quantile(draws$mu,c(.025,.975)))
}
sessionInfo()
