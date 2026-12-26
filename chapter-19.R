# Run from the book project directory. Install once: install.packages('bayesmeta')
library(bayesmeta)
d <- read.csv('bayesmeta-clinical.csv')
stopifnot(all(is.finite(d$y)), all(d$se > 0))
fit_model <- function(a) bayesmeta(y=d$y, sigma=d$se, labels=d$study,
  mu.prior.mean=0, mu.prior.sd=2,
  tau.prior=function(t) 2*dnorm(t,0,a)*(t>=0))
fit <- fit_model(2)
print(fit)
print(fit$summary)
print(fit$pposterior(mu=-3))
print(fit$qposterior(mu.p=c(.025,.975)))
print(fit$qposterior(mu.p=c(.025,.975), predict=TRUE))
pdf('bayesmeta-package-plots.pdf'); plot(fit); dev.off()
scales <- c(.5,1,2,5)
print(sapply(scales,function(a) fit_model(a)$pposterior(mu=-3)))
# Independent base-R integration benchmark, avoiding package-specific APIs.
benchmark <- function(a) {
 t <- seq(0,24,by=.001); w <- outer(t,d$se^2,function(t,v) 1/(t^2+v))
 A <- .25+rowSums(w); B <- drop(w %*% d$y); C <- drop(w %*% d$y^2)
 logg <- .5*(rowSums(log(w))-log(A)-C+B^2/A)+dnorm(t,0,a,log=TRUE)
 p <- exp(logg-max(logg)); p[c(1,length(p))] <- p[c(1,length(p))]/2; p <- p/sum(p)
 M <- B/A; V <- 1/A
 c(mu=sum(p*M),tau=sum(p*t),benefit=sum(p*pnorm(-3,M,sqrt(V))))
}
print(sapply(scales,benchmark)); sessionInfo()
