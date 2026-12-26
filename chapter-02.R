p <- .02; s <- .9; c <- .95
positive <- p*s/(p*s+(1-p)*(1-c))
negative <- p*(1-s)/(p*(1-s)+(1-p)*c)
odds <- p/(1-p)*(s/(1-c))^2
stopifnot(all.equal(positive,180/670), all.equal(negative,20/9330), all.equal(odds/(1+odds),324/373))
stopifnot(all.equal(integrate(function(p) dbinom(3,5,p),0,1)$value,1/6))
print(c(positive=positive,negative=negative,two_positive=odds/(1+odds)))
