#uniform, exponential, Laplace, lognormal
library(VGAM)

N <- 1000
K <- 100000

rho <- function (func, sd)
{
  rv_n <- c(1:N) 
  rv_n <- lapply(rv_n, func)
  rv_n.sum.df <- data.frame(matrix(0, nrow = K, ncol = N))
  rv_n.sum.df[,1] <- unlist(rv_n[1])
  
  for (n in 2:N)
  {
    rv_n.sum.df[,n] <- unlist(rv_n[n]) + rv_n.sum.df[, n - 1]
  }
  for (n in 1:N)
  {
    rv_n.sum.df[,n] <- rv_n.sum.df[, n] / sqrt(n) / sd
  }
  rv_n.sum.df.ecdf <- c(1:N)
  rv_n.sum.df.ecdf <- lapply(rv_n.sum.df, ecdf)
  rv_n.sum.df.rho <- c(1:N)
  for (n in 1:N)
  {
    rv_n.sum.df.rho[n] <- max(abs(rv_n.sum.df.ecdf[[n]](rv_n.sum.df[,n]) - 
                                     pnorm(rv_n.sum.df[,n]))) * sd ^ 3
  }
  return(rv_n.sum.df.rho)
}

unif.mean <- 0
unif.sd <- 10
unif.cam3 <- integrate(
  function(x) 
    abs(x - unif.mean) ^ 3 * dunif(x, -sqrt(12) * unif.sd / 2 + unif.mean, 
                                   sqrt(12) * unif.sd / 2 + unif.mean), 
  -Inf, +Inf)
unif_rho <- rho(function(x) runif(K, -sqrt(12) * unif.sd / 2 + unif.mean, 
                                  sqrt(12) * unif.sd / 2 + unif.mean) - 
                  unif.mean, 
                sd = unif.sd) / unif.cam3$value
saveRDS(unif_rho, file = "unif_rho.rds")

laplace.mean <- 0
laplace.sd <- 1
laplace.cam3 <- integrate(
  function(x) abs(x - laplace.mean) ^ 3 * dlaplace(x, 0, 1 / sqrt(2)),
  -Inf, +Inf)
laplace_rho <- rho(function(x) rlaplace(K, laplace.mean, laplace.sd / sqrt(2)) - 
                     laplace.mean,
                   laplace.sd) / laplace.cam3$value
saveRDS(laplace_rho, file = "laplace_rho.rds")

lnorm.meanlog <- 0
lnorm.sdlog <- 1
lnorm.mean <- exp(lnorm.meanlog + lnorm.sdlog ^ 2 / 2)
lnorm.sd <- sqrt((exp(lnorm.sdlog ^ 2) - 1) * exp(2 * lnorm.meanlog + 
                                                    lnorm.sdlog ^ 2))
lnorm.cam3 <- integrate(
  function(x) abs(x - lnorm.mean) ^ 3 * dlnorm(x, meanlog = lnorm.meanlog, 
                                               sdlog = lnorm.sdlog), 
  -Inf, +Inf)
lnorm_rho <- rho(function(x) rlnorm(K, meanlog = lnorm.meanlog, 
                                    sdlog = lnorm.sdlog) - lnorm.mean,
                 lnorm.sd) / lnorm.cam3$value
saveRDS(lnorm_rho, file = "lnorm_rho.rds")

exp.rate <- 1
exp.mean <- 1 / exp.rate
exp.sd <- 1 / exp.rate
exp.cam3 <- integrate(
  function(x) abs(x - lnorm.mean) ^ 3 * dexp(x, rate = exp.rate), -Inf, +Inf)
exp_rho <- rho(function(x) rexp(K, rate = exp.rate) - exp.mean, exp.sd) /
  exp.cam3$value
saveRDS(exp_rho, file = "exp_rho.rds")

t.df <- 5
t.mean <- 0
t.sd <- sqrt(t.df / (t.df - 2))
t.cam3 <- integrate(
  function(x) abs(x - t.mean) ^ 3 * dt(x, df = t.df), -Inf, +Inf)
t_rho <- rho(function(x) rt(K, df = t.df), t.sd) / t.cam3$value
saveRDS(t_rho, file = "t_rho.rds")

chisq.df <- 5
chisq.mean <- chisq.df
chisq.sd <- sqrt(2 * chisq.df)
chisq.cam3 <- integrate(
  function(x) abs(x - chisq.mean)^3 * dchisq(x, df = chisq.df), -Inf, +Inf)
chisq_rho <- rho(function(x) rchisq(K, df = chisq.df) - chisq.mean, chisq.sd) / 
  chisq.cam3$value
saveRDS(chisq_rho, file = "chisq_rho.rds")