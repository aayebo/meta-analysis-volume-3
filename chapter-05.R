m <- -2.56; s <- 1.2
print(qnorm(c(.05,.95),m,s)); print(pnorm(c(0,-3),m,s)); print(diff(pnorm(c(-1,1),m,s)))
f <- function(q) diff(qbeta(c(q,q+.95),20,4))
a <- optimize(f,c(0,.05))$minimum
print(qbeta(c(.025,.975),20,4)); print(qbeta(c(a,a+.95),20,4))
for (v in c(0,4,8)) print(qnorm(c(.025,.975),m,sqrt(s^2+v)))
q <- pnorm(-3,m,s); print(rbind(c(1-q,3*q),c(3*(1-q),q)))
print(pnorm(.2,.3,c(.15,sqrt(.15^2+.25^2)),lower.tail=FALSE))
