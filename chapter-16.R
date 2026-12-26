y <- c(-4,-7,-2,-5); v <- c(1,4,2.25,4)
L <- function(t) { d <- v+t^2; A <- .25+sum(1/d); B <- sum(y/d); C <- sum(y^2/d); exp(-.5*(length(y)*log(2*pi)+sum(log(d))+log(4*A)+C-B^2/A)) }
bf <- function(a) integrate(function(t) vapply(t,L,numeric(1))*2*dnorm(t,0,a),0,Inf,abs.tol=1e-12)$value/L(0)
a <- c(.5,1,2,5,10); b <- sapply(a,bf); print(data.frame(scale=a,BF10=b,probability=b/(1+b)))
