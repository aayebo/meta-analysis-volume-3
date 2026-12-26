m0 <- 0; s0 <- 2; y <- -4; se <- 1.5
V <- 1 / (1/s0^2 + 1/se^2)
m <- V * (m0/s0^2 + y/se^2)
print(c(mean=m, sd=sqrt(V)))
print(qnorm(c(.025,.975),m,sqrt(V)))
print(pnorm(c(0,-3),m,sqrt(V)))
