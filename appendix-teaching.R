grid_fit <- function(y, se, upper=24, step=.001) {
 t <- seq(0, upper, by=step)
 d <- outer(t^2, se^2, "+")
 A <- .25 + rowSums(1/d)
 B <- as.vector((1/d) %*% y)
 C <- as.vector((1/d) %*% (y^2))
 logw <- -.5*(rowSums(log(d))+log(4*A)+C-B^2/A+t^2/4)
 w <- exp(logw-max(logw)); w[c(1,length(w))] <- w[c(1,length(w))]/2
 w <- w/sum(w)
 c(mean_mu=sum(w*B/A),mean_tau=sum(w*t),prob_mu_le_minus3=sum(w*pnorm((-3-B/A)*sqrt(A))))
}
