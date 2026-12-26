d <- read.csv('common-clinical.csv')
tau <- seq(0,30,by=.001)
w <- outer(tau^2,d$vi,'+')^(-1)
V <- 1/(.25+rowSums(w)); M <- V*drop(w %*% d$yi)
logL <- .5*log(V/4)+.5*rowSums(log(w))-.5*(drop(w %*% (d$yi^2))-M^2/V)
for(a in c(.5,1,2,5)) {
  lp <- logL-tau^2/(2*a^2); p <- exp(lp-max(lp)); p[c(1,length(p))] <- p[c(1,length(p))]/2; p <- p/sum(p)
  cdf <- function(x,predict=FALSE) sum(p*pnorm(x,M,sqrt(V+if(predict) tau^2 else 0)))
  q <- function(prob,predict=FALSE) uniroot(function(x) cdf(x,predict)-prob,c(-100,100))$root
  print(c(scale=a,tau_mean=sum(p*tau),mu_mean=sum(p*M),mu_sd=sqrt(sum(p*(V+M^2))-sum(p*M)^2),lower=q(.025),upper=q(.975),prob_benefit=cdf(-3),pred_lower=q(.025,TRUE),pred_upper=q(.975,TRUE)))
}
