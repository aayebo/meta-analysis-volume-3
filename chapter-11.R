y <- c(-4,-7,-2,-5); v <- c(1,4,2.25,4)
calc <- function(t) {
 w <- 1/(v+t^2); A <- .25+sum(w); B <- sum(w*y)
 c(loglik=-.5*(sum(log(v+t^2))+log(A)+sum(w*y^2)-B^2/A), M=B/A,V=1/A)
}
g <- function(t) vapply(t,function(x) exp(calc(x)[1]-x^2/8),numeric(1))
h <- function(t) vapply(t,function(x) {a<-calc(x); pnorm((-3-a[2])/sqrt(a[3]))},numeric(1))
Z <- integrate(g,0,Inf)$value
print(c(mean_tau=integrate(function(t)t*g(t),0,Inf)$value/Z,prob=integrate(function(t)h(t)*g(t),0,Inf)$value/Z))
for (J in c(12,120,1200)) {t<-seq(0,12,length.out=J+1); w<-g(t); w[c(1,J+1)]<-w[c(1,J+1)]/2; w<-w/sum(w); print(c(J=J,mean_tau=sum(w*t),prob=sum(w*h(t))))}
set.seed(202611); t<-abs(rnorm(10000,0,2)); lw<-vapply(t,function(x)calc(x)[1],numeric(1)); w<-exp(lw-max(lw)); w<-w/sum(w); print(c(mean_tau=sum(w*t),prob=sum(w*h(t)),ESS=1/sum(w^2)))
