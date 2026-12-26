d <- read.csv('bayesmeta-clinical.csv')
stopifnot(!anyDuplicated(d$study), all(is.finite(d$y)), all(is.finite(d$se)), all(d$se>0))
ref <- function(s, upper=24, step=.001) {
 t <- seq(0,upper,by=step); D <- outer(t^2,d$se^2,'+'); A <- .25+rowSums(1/D); B <- rowSums(sweep(1/D,2,d$y,'*')); C <- rowSums(sweep(1/D,2,d$y^2,'*'))
 l <- -.5*(nrow(d)*log(2*pi)+rowSums(log(D))+log(4*A)+C-B^2/A)+dnorm(t,0,s,log=TRUE)+log(2)
 l[c(1,length(l))] <- l[c(1,length(l))]-log(2); w <- exp(l-max(l)); w <- w/sum(w); m <- B/A
 c(scale=s,mean_mu=sum(w*m),mean_tau=sum(w*t),prob_meaningful=sum(w*pnorm(-3,m,sqrt(1/A))))
}
write.csv(as.data.frame(t(sapply(c(.5,1,2,5),ref))), 'appendix-r-sensitivity.csv',row.names=FALSE)
if(requireNamespace('bayesmeta',quietly=TRUE)) { fit <- bayesmeta::bayesmeta(y=d$y,sigma=d$se,labels=d$study,mu.prior.mean=0,mu.prior.sd=2,tau.prior=function(t) 2*dnorm(t,0,2)*(t>=0)); print(fit$summary); print(fit$pposterior(mu=-3)) }
sessionInfo()
