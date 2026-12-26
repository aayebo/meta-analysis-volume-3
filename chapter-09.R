d <- read.csv('common-effect-data.csv'); z <- seq(0,80,by=.001)
w <- 1/outer(d$variance,z^2,'+'); V <- 1/(.25+colSums(w)); M <- V*colSums(w*d$effect)
ll <- .5*log(V/4)-.5*(colSums(log(1/w))+colSums(w*d$effect^2)-M^2/V)
trap <- function(x) sum((head(x,-1)+tail(x,-1))/2)*.001
b <- 4*qgamma(.5,shape=2); ig <- numeric(length(z)); j <- z>0; ig[j] <- 2*dgamma(1/z[j]^2,shape=2,rate=b)/z[j]^3
p <- list(HN=2*dnorm(z,sd=2/qnorm(.75)),HC=2*dcauchy(z,scale=2),HT=2*dt(z/(2/qt(.75,3)),3)/(2/qt(.75,3)),EXP=dexp(z,rate=log(2)/2),IG=ig)
for(n in names(p)){h <- p[[n]]*exp(ll-max(ll)); h <- h/trap(h); F <- c(0,cumsum((head(h,-1)+tail(h,-1))*.0005)); mix <- function(x,pred=FALSE) trap(h*pnorm(x,M,sqrt(V+if(pred) z^2 else 0))); quant <- function(p,pred=FALSE) uniroot(function(x) mix(x,pred)-p,c(-100,100))$root; print(list(prior=n,tau=approx(F,z,xout=c(.025,.5,.975),ties='ordered')$y,mu=trap(h*M),CI=sapply(c(.025,.975),quant),PI=sapply(c(.025,.975),quant,pred=TRUE),prob=mix(-3)))}
