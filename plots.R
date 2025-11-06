library(ggplot2)
library(svglite)

laplace_rho <- readRDS("laplace_rho.rds")
unif_rho <- readRDS("unif_rho.rds")
lnorm_rho <- readRDS("lnorm_rho.rds")
exp_rho <- readRDS("exp_rho.rds")
t_rho <- readRDS("t_rho.rds")
chisq_rho <- readRDS("chisq_rho.rds")

#beress_rho.low <- unlist(lapply(c(1:N), function(x) (sqrt(10) + 3) / 
#                            (6 * sqrt(2 * pi)) / sqrt(x)))

laplace_rho.df <- data.frame(x = c(1:N), y = laplace_rho)
unif_rho.df <- data.frame(x = c(1:N), y = unif_rho)
lnorm_rho.df <- data.frame(x = c(1:N), y = lnorm_rho)
exp_rho.df <- data.frame(x = c(1:N), y = exp_rho)
t_rho.df <- data.frame(x = c(1:N), y = t_rho)
chisq_rho.df <- data.frame(x = c(1:N), y = chisq_rho)

#beress_rho.low.df <- data.frame(x = c(1:N), y = beress_rho.low)

laplace_rho.df$group <- "laplace"
unif_rho.df$group <- "unif"
lnorm_rho.df$group <- "lnorm"
exp_rho.df$group = "exp"
t_rho.df$group = "student"
chisq_rho.df$group = "chisq"
#beress_rho.low.df$group = "theorbound"

df <- rbind(laplace_rho.df, unif_rho.df, lnorm_rho.df, exp_rho.df, t_rho.df, 
            chisq_rho.df)

plot <- ggplot(data = df, aes(x, y, group = group, col = group)) + geom_line() + 
  labs(x = "Quantity of random variables", y = "Rho", 
       color = "CDF")
plot
ggsave(filename = "contin_distr.svg", plot = plot)