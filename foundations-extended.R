# Independent calculations; base R only
coverage <- function(t) pnorm(t+1.96*sqrt(2))-pnorm(t-1.96*sqrt(2))
print(coverage(c(0,3)))
a <- 19*20/(22*23); b <- 6*7/(102*103)
print(.02*a/(.02*a+.98*b))
s <- log(2)/1.96; v <- 1/(1/s^2+16); m <- -6.4*v
print(c(m=m,sd=sqrt(v),median=exp(m),mean=exp(m+v/2)))
print(dnbinom(0,size=10,prob=450/650))
print(400*10/450+400^2*10/450^2)
