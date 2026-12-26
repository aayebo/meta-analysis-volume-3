p <- .2; BF <- 3
BF*p/(1-p+BF*p)
r <- seq(-4,4,length.out=300)
plot(r,r,type="l"); lines(r,5*r/(4+r^2),col=2)
rho <- .8
sqrt(.02*(1+rho))
