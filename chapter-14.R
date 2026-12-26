# Reproducible AR(1) diagnostic demonstration; requires posterior.
set.seed(202614)
a <- array(NA_real_, c(5000,4,2),dimnames=list(NULL,NULL,c('regular','sticky')))
for(j in 1:4) for(k in 1:2) {
 rho <- c(.3,.99)[k]; x <- numeric(6000); x[1] <- j-2.5
 for(i in 2:6000) x[i] <- rho*x[i-1]+rnorm(1,sd=sqrt(1-rho^2))
 a[,j,k] <- tail(x,5000)
}
print(posterior::summarise_draws(posterior::as_draws_array(a), 'mean','rhat','ess_bulk','ess_tail','mcse_mean'))
