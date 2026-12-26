y <- c(-4,-7,-2,-5)
v <- c(1,4,2.25,4)
tau <- seq(0,24,by=.001)
w <- 1/outer(tau^2,v,"+")
V <- 1/(.25+rowSums(w)); M <- V*drop(w %*% y)
logp <- -.5*(rowSums(log(outer(tau^2,v,"+")))+log(4/V)+drop(w %*% (y^2))-M^2/V)-tau^2/8
p <- exp(logp-max(logp)); p[c(1,length(p))] <- p[c(1,length(p))]/2; p <- p/sum(p)
for (extra in list(0,tau^2,tau^2+4)) {
 F <- function(x) sum(p*pnorm(x,M,sqrt(V+extra)))
 print(c(mean=sum(p*M),lower=uniroot(function(x) F(x)-.025,c(-50,50))$root,upper=uniroot(function(x) F(x)-.975,c(-50,50))$root,benefit=F(0),meaningful=F(-3)))
}
