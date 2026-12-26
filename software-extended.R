d <- read.csv("bayesmeta-clinical.csv")
benchmark <- function(c) {
 t <- seq(0,24,by=.001)*c; y <- d$y*c; se <- d$se*c
 w <- outer(t,se^2,function(t,v) 1/(t^2+v))
 A <- 1/(2*c)^2+rowSums(w); B <- drop(w %*% y); C <- drop(w %*% y^2)
 l <- .5*(rowSums(log(w))-log(A)-C+B^2/A)+dnorm(t,0,2*c,log=TRUE)
 p <- exp(l-max(l)); p[c(1,length(p))] <- p[c(1,length(p))]/2; p <- p/sum(p)
 c(mu=sum(p*B/A),tau=sum(p*t),benefit=sum(p*pnorm(-3*c,B/A,sqrt(1/A))))
}
a <- sapply(c(1,10,.1),benchmark); print(a); stopifnot(max(abs(a[3,]-a[3,1]))<1e-8)
