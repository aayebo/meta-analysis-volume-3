library(bayesmeta)
d <- read.csv("bayesmeta-clinical.csv")
stopifnot(all(is.finite(d$y)),all(d$se>0),!anyDuplicated(d$study))
for (s in list(d$se,d$se^2)) {
 f <- bayesmeta(y=d$y,sigma=s,labels=d$study,mu.prior.mean=0,mu.prior.sd=2,tau.prior=function(t) 2*dnorm(t,0,2)*(t>=0))
 print(f$summary); print(f$pposterior(mu=-3))
}
sessionInfo()
