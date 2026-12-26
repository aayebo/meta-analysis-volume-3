A <- 20; B <- 4
print(c(mean=A/(A+B), sd=sqrt(A*B/((A+B)^2*(A+B+1))), qbeta(c(.025,.975),A,B)))
print(exp(lbeta(A+10,B)-lbeta(A,B)))
print(qgamma(c(.025,.975),shape=8,rate=400))
y <- c(-4,-7,-2,-5); v <- c(1,4,2.25,4)
V <- 1/(1/4+sum(1/v)); print(c(mean=V*sum(y/v),sd=sqrt(V)))
x <- c(2,4,6,8,10); k <- 1+length(x); a <- 2+length(x)/2
b <- 4+sum((x-mean(x))^2)/2+length(x)*mean(x)^2/(2*k)
print(c(location=sum(x)/k,df=2*a,scale=sqrt(b/(a*k)),predictive_scale=sqrt(b*(1+1/k)/a)))
