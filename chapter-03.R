update_normal <- function(y,se,m0,s0) {
 v <- 1/(1/s0^2+1/se^2); m <- v*(m0/s0^2+y/se^2)
 c(mean=m,sd=sqrt(v),lower=m+qnorm(.025)*sqrt(v),upper=m+qnorm(.975)*sqrt(v),meaningful=pnorm(-3,m,sqrt(v)),predictive_tail=2*pnorm(-abs(y-m0)/sqrt(s0^2+se^2)))
}
print(sapply(c(1,2,5),function(s) update_normal(-4,1.5,0,s)))
y <- c(-4,-7,-2,-5); v <- c(1,4,2.25,4)
for(s in c(2,5)) { V <- 1/(sum(1/v)+1/s^2); print(c(mean=V*sum(y/v),sd=sqrt(V))) }
