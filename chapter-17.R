# Base R: joint-grid sensitivity analysis
mu <- seq(-25,15,.05); tau <- seq(0,20,.05)
g <- expand.grid(mu=mu,tau=tau); v <- c(1,4,2.25,4)
fit <- function(y,m=0,s=2,df=Inf){
  lp <- dnorm(g$mu,m,s,log=TRUE)+dnorm(g$tau,0,2,log=TRUE)
  for(i in seq_along(y)){
    b <- sqrt(v[i]+g$tau^2)
    if(is.finite(df)){ b <- b*sqrt((df-2)/df); lp <- lp+dt((y[i]-g$mu)/b,df,log=TRUE)-log(b) }
    else lp <- lp+dnorm(y[i],g$mu,b,log=TRUE)
  }
  lp[g$tau==0] <- lp[g$tau==0]+log(.5)
  p <- exp(lp-max(lp)); p <- p/sum(p)
  pm <- rowSums(matrix(p,nrow=length(mu)))
  ci <- approx(cumsum(pm)-pm/2,mu,xout=c(.025,.975),ties='ordered')$y
  c(mean_mu=sum(p*g$mu),lower=ci[1],upper=ci[2],mean_tau=sum(p*g$tau),prob=sum(pm[mu < -3])+pm[which.min(abs(mu+3))]/2)
}
y <- c(-4,-7,-2,-5); z <- c(-4,-7,-2,12)
print(rbind(baseline=fit(y),skeptical=fit(y,s=1),enthusiastic=fit(y,m=-4),weak=fit(y,s=5),outlier_normal=fit(z),outlier_t=fit(z,df=4),baseline_t=fit(y,df=4)))
