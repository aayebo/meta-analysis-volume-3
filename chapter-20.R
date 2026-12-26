# Run from the book project directory after installing CmdStan.
library(brms)
library(cmdstanr)
library(posterior)
d <- data.frame(study=factor(LETTERS[1:4]), y=c(-4,-7,-2,-5), se=c(1,2,1.5,2))
p <- c(prior(normal(0,2), class=Intercept), prior(normal(0,2), class=sd))
f <- brm(y | se(se, sigma=FALSE) ~ 1 + (1|study), data=d,
         family=gaussian(), prior=p, backend='cmdstanr', chains=4,
         iter=4000, warmup=2000, seed=202620, control=list(adapt_delta=.95))
print(summary(f))
print(posterior::summarise_draws(as_draws_array(f)))
mod <- cmdstan_model('chapter-20.stan')
s <- mod$sample(data=list(K=nrow(d), y=d$y, se=d$se), seed=202620,
                chains=4, iter_warmup=2000, iter_sampling=2000,
                adapt_delta=.95)
print(s$summary(c('mu','tau','theta_new','y_new')))
print(s$diagnostic_summary())
a <- as_draws_df(s$draws())
print(mean(a$mu <= -3))
print(quantile(a$theta_new,c(.025,.975)))
print(quantile(a$y_new,c(.025,.975)))
# Educational moderator example: independent studies.
e <- data.frame(study=factor(LETTERS[1:6]), online=c(0,0,0,1,1,1),
                y=c(.2,.35,.1,.5,.65,.4), se=sqrt(rep(c(.04,.05,.06),2)))
g <- brm(y | se(se,sigma=FALSE) ~ 0 + Intercept + online + (1|study),
         data=e, family=gaussian(), backend='cmdstanr',
         prior=c(prior(normal(0,.5),class=b),prior(normal(0,.3),class=sd)),
         chains=4, iter=4000, seed=202620)
print(summary(g))
writeLines(capture.output(sessionInfo()),'chapter-20-session.txt')
