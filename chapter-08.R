d <- read.csv("common-effect-data.csv")
y <- d$effect; v <- d$variance
t <- seq(0,16,by=.001)
trap <- function(z) sum((head(z,-1)+tail(z,-1))/2)*.001
w <- 1/outer(t^2,v,"+")
V <- 1/(.25+rowSums(w)); M <- V*drop(w %*% y)
l <- -t^2/8+.5*log(V)-.5*rowSums(log(outer(t^2,v,"+")))-.5*(drop(w %*% y^2)-M^2/V)
q <- exp(l-max(l)); q <- q/trap(q)
for(i in seq_along(y)) {
 B <- t^2/(t^2+v[i]); h <- B*y[i]+(1-B)*M
 c <- B*v[i]+(1-B)^2*V
 m <- trap(q*h); sd <- sqrt(trap(q*(c+h^2))-m^2)
 F <- function(x) trap(q*pnorm(x,h,sqrt(c)))
 print(c(mean=m,sd=sd,lower=uniroot(function(x) F(x)-.025,c(-30,20))$root,upper=uniroot(function(x) F(x)-.975,c(-30,20))$root))
}
