d <- read.csv('common-effect-data.csv')
fit <- function(y,v,m0=0,s0=2){ V <- 1/(1/s0^2+sum(1/v)); m <- V*(m0/s0^2+sum(y/v)); c(mean=m,sd=sqrt(V),lower=m+qnorm(.025)*sqrt(V),upper=m+qnorm(.975)*sqrt(V),prob=pnorm(-3,m,sqrt(V))) }
print(fit(d$effect,d$variance))
print(sapply(c(1,2,5),function(s) fit(d$effect,d$variance,s0=s)))
stopifnot(isTRUE(all.equal(fit(d$effect,d$variance),fit(rev(d$effect),rev(d$variance)))))
