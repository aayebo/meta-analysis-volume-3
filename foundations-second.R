# Independent teaching calculations
print(c(mean=(-4+2/4)/(1/4+1+1/4), sd=sqrt(1/1.5)))
print((.02*19/22)/(.02*19/22+.98*6/102))
print(-4/sqrt(c(1,25)+2.25))
k <- 0:30
p <- exp(lchoose(30,k)+lbeta(14+k,40-k)-lbeta(14,10))
print(c(sum(p),sum(k*p),sum((k-sum(k*p))^2*p)))
print(pnorm(1,-2.56,1.2)-pnorm(-1,-2.56,1.2))
