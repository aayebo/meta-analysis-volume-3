set.seed(202612)
y <- c(-4,-7,-2,-5); v <- c(1,4,2.25,4)
calc <- function(t) {w <- 1/(v+t^2); A <- .25+sum(w); B <- sum(w*y); C <- sum(w*y^2); c(logp=-.5*(sum(log(v+t^2))+log(A)+C-B^2/A)-t^2/8,m=B/A,V=1/A)}
logtarget <- function(z) {if(abs(z)>40) return(-Inf); calc(exp(z))[1]+z}
run <- function(z, step=.9) {out <- matrix(NA,10000,3); acc <- 0; for(i in 1:12000) {p <- z+rnorm(1,0,step); yes <- log(runif(1)) < logtarget(p)-logtarget(z); if(yes) z <- p; if(i>2000) {acc <- acc+yes; t <- exp(z); a <- calc(t); out[i-2000,] <- c(t,rnorm(1,a[2],sqrt(a[3])),pnorm(-3,a[2],sqrt(a[3])))}}; list(draws=out,summary=c(acceptance=acc/10000,colMeans(out)))}
chains <- lapply(c(-3,-1,0,2),run); print(do.call(rbind,lapply(chains,`[[`,"summary")))
