d <- read.csv("bayesmeta-clinical.csv")
calc <- function(scale=2, upper=24, step=.001) {
 t <- seq(0,upper,by=step)
 z <- sapply(t,function(tau) {
  v <- d$se^2+tau^2; A <- .25+sum(1/v); B <- sum(d$y/v)
  c(m=B/A,V=1/A,logw=-.5*(sum(log(v))+log(4*A)+sum(d$y^2/v)-B^2/A)+dnorm(tau,0,scale,log=TRUE))
 })
 w <- exp(z[3,]-max(z[3,])); w[c(1,length(w))] <- w[c(1,length(w))]/2; w <- w/sum(w)
 c(mean=sum(w*z[1,]),prob=sum(w*pnorm(-3,z[1,],sqrt(z[2,]))),tau=sum(w*t))
}
print(sapply(c(.5,1,2,5),calc))
