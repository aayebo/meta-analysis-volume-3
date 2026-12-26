y <- c(.2,.35,.1,.5,.65,.4); v <- c(.04,.05,.06,.04,.05,.06)
X <- cbind(1,c(0,0,0,1,1,1)); P <- diag(4,2)
tau <- seq(0,3,by=.001)
fit <- lapply(tau,function(t){d <- v+t^2; A <- P+crossprod(X,X/d); S <- solve(A); b <- crossprod(X,y/d); m <- S%*%b; list(m=m,S=S,l=-.5*(sum(log(d))+as.numeric(determinant(A,logarithm=TRUE)$modulus)+sum(y^2/d)-sum(b*m)+(t/.3)^2))})
l <- sapply(fit,`[[`,'l'); l[c(1,length(l))] <- l[c(1,length(l))]+log(.5); w <- exp(l-max(l)); w <- w/sum(w)
for(a in list(c(1,0),c(1,1),c(0,1))){m <- sapply(fit,function(z)sum(a*z$m)); s <- sapply(fit,function(z)sqrt(drop(t(a)%*%z$S%*%a))); F <- function(q)sum(w*pnorm(q,m,s)); print(c(mean=sum(w*m),lower=uniroot(function(q)F(q)-.025,c(-5,5))$root,upper=uniroot(function(q)F(q)-.975,c(-5,5))$root,prob_positive=1-F(0)))}
