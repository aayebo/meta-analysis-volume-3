set.seed(202613)
y <- c(-4,-7,-2,-5); v <- c(1,4,2.25,4)
logp <- function(q) { d <- v+exp(2*q[2]); -.5*sum(log(d)+(y-q[1])^2/d)-q[1]^2/8-exp(2*q[2])/8+q[2] }
run <- function(gibbs=FALSE) {
 q <- c(-3,0); a <- matrix(NA_real_,12000,2)
 for(i in seq_len(nrow(a))) {
  if(gibbs) { w <- 1/(v+exp(2*q[2])); V <- 1/(.25+sum(w)); q[1] <- rnorm(1,V*sum(w*y),sqrt(V)); p <- q+c(0,rnorm(1,0,.8)) }
  else p <- q+rnorm(2,0,c(.9,.8))
  if(log(runif(1)) < min(0,logp(p)-logp(q))) q <- p
  a[i,] <- c(q[1],exp(q[2]))
 }
 a[2001:12000,]
}
for(g in c(FALSE,TRUE)) { a <- run(g); print(colMeans(a)); print(mean(a[,1]<=-3)) }
