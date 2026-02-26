# library
library(MASS)
library(ggplot2)
library(dplyr)
source("scripts/functions.R")

set.seed(123456)

# load("data/simulated_data.RData")
load("data/pi_densities.RData")
load("data/empirical_densities_update.RData")

# variables
N = 100                                                                          # number of samples
J = 600                                                                         # number of features


# theta
mu_l = sample(density_control_means$x, J, prob = density_control_means$y, replace = TRUE) + rnorm(J, 0, density_control_means$bw)
mu_t = sample(density_tumor_means$x, J, prob = density_tumor_means$y, replace = TRUE) + rnorm(J, 0, density_tumor_means$bw)
sig_l = sample(density_control_sd$x, J, prob = density_control_sd$y, replace = TRUE) + rnorm(J, 0, density_control_sd$bw)
sig_t = sample(density_tumor_sd$x, J, prob = density_tumor_sd$y, replace = TRUE) + rnorm(J, 0, density_tumor_sd$bw)

mu_l = cbind(mu_l, mu_l)
mu_t = cbind(mu_t, mu_t)
sig_l = cbind(sig_l, sig_l)
sig_t = cbind(sig_t, sig_t)

mu_l[,2] = mu_l[,2]*runif(J,1, 1.2); #sig_l[,2] = sig_l[,2]*runif(J,1.1,1.5); sig_t[,2] = sig_t[,2]*runif(J,1.1,1.5)
rho_t = runif(J, 0.9, 1) #rep(0,J)
rho_l =  runif(J, 0.5, 0.9) #rep(0,J)#


# pi
p_0 = (sample(p0_den$x[58:334], N, prob = p0_den$y[58:334], replace = TRUE) + rnorm(N, 0, p0_den$bw))/100; p_0[p_0<0] = 0
p_1 = (sample(p1_den$x, N, prob = p1_den$y, replace = TRUE) + rnorm(N, 0, p1_den$bw)); p_1[p_1<0] = 0


p_1 = rep(0, N)
for (i in 1:(N/2)) {
  p_1[i] = runif(1,min(0.003, p_0[i]),min(p_0[i], 0.1)) #p_1[i] = runif(1,min(0.0003, p_0[i]),min(0.05, p_0[i])) #

}

par(mfrow = c(3, 2))
df_mu <- data.frame(
  type = c( rep("background t=0", J), rep("background t=1", J), rep("tumour", J) ),
  value = c( mu_l[,1], mu_l[,2], mu_t[,1] )
)

plt_mu <- df_mu %>%
  ggplot( aes(x=value, fill=type)) +
  geom_histogram( color="#e9ecef", alpha=0.6, position = 'identity') +
  scale_fill_manual(values=c(viridis::magma(10)[c(8,9,4)])) +
  theme_minimal() +
  labs(fill="", title = "means")

df_sg <- data.frame(
  type = c( rep("background t=0", J), rep("background t=1", J), rep("tumour", J) ),
  value = c( sig_l[,1], sig_l[,2], sig_t[,1] )
)

plt_sg <- df_sg %>%
  ggplot( aes(x=value, fill=type)) +
  geom_histogram( color="#e9ecef", alpha=0.6, position = 'identity') +
  scale_fill_manual(values=c(viridis::magma(10)[c(8,9,4)])) + theme_minimal()+
  theme(legend.position="none")+
  labs(fill="", title = "std. dev")

df_pi <- data.frame(
  type = c(  rep("p0", N), rep("p1", N) ),
  value = c( p_0, p_1 )
)

plt_pi <- df_pi %>%
  ggplot( aes(x=value, fill=type)) +
  geom_histogram( color="#e9ecef", alpha=0.6, position = 'identity') +
  scale_fill_manual(values=c(viridis::magma(10)[c(7,9)]), labels = c(expression(paste(pi^"0")), expression(paste(pi^"1")))) +
  theme_minimal() +
  labs(fill="", title = expression(bold(paste(pi^"0", " and ", pi^"1"))))


get_legend<-function(plt){
  tmp <- ggplot_gtable(ggplot_build(plt))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}
legend <- get_legend(plt_mu)
plt_mu <- plt_mu + theme(legend.position="none")
gridExtra::grid.arrange(plt_mu, plt_sg, legend, plt_pi, ncol=4, widths=c(2.3, 2.3, 0.35,2.3))


#  generate data
data_norm = getConv(p_0, p_1, mu_t, mu_l, sig_t, sig_l, rho_t= rho_t,  rho_l=rho_l, rho_e = 0, sig_e1 = 0.6, sig_e2 = 0.7); data1 = data_norm$baseline; data2=data_norm$post_surgery


# plot latent components
j=sample(1:J, 12)
data_melt <- data.frame(rbind(reshape2::melt(data.frame(type="bckg0",log(data_norm$bckg[[1]][,j] + 1))),
                              reshape2::melt(data.frame(type="bckg1",log(data_norm$bckg[[2]][,j] + 1))),
                              reshape2::melt(data.frame(type="tmr0",log(data_norm$tmr[[1]][,j] + 1))),
                              reshape2::melt(data.frame(type="tmr1",log(data_norm$tmr[[2]][,j] + 1)))))

plot_meth = ggplot2::ggplot(data_melt, aes(x = value, fill = type)) +
  geom_histogram(aes(y = ..density..), binwidth = 0.5, alpha = 0.5, position = "identity") +
  geom_density(alpha = 0.7) + scale_fill_manual(values=c(viridis::magma(10)[c(9,10, 4,5)])) +
  theme_minimal() + facet_wrap(~variable, scales = "free") +
  labs(x = "Value", y = "Density", title = "Simulated densities") +
  theme(legend.position = "bottom")
dev.new();print(plot_meth)

data_l <- merge(reshape2::melt(data.frame(id = 1:N, log(data_norm$bckg[[1]] + 1)), id.vars = "id"),
                reshape2::melt(data.frame(id = 1:N, log(data_norm$bckg[[2]] + 1)), id.vars = "id"), by =c("id", "variable"))
pl=ggplot(data_l, aes(value.x, value.y)) +
  ggdensity::geom_hdr_lines(
    aes(color = after_stat(probs)),
    alpha = 1#, ylim = c(0, 7), xlim = c(0,7)
  ) + labs(x = "t0", y = "t1") +  scale_x_continuous(limits = c(0, 7)) + scale_y_continuous(limits = c(0, 7)) +
  theme(legend.position = "none")


data_t <- merge(reshape2::melt(data.frame(id = 1:N, log(data_norm$tmr[[1]] + 1)), id.vars = "id"),
                reshape2::melt(data.frame(id = 1:N, log(data_norm$tmr[[2]] + 1)), id.vars = "id"), by =c("id", "variable"))
pt=ggplot(data_t, aes(value.x, value.y)) +
  ggdensity::geom_hdr_lines(
    aes(color = after_stat(probs)),
    alpha = 1# , ylim = c(0, 7), xlim = c(0,7)
  ) + labs(x = "t0", y = "t1") + scale_x_continuous(limits = c(0, 7)) + scale_y_continuous(limits = c(0, 7))


# plot data
data_y <- merge(reshape2::melt(data.frame(id = 1:N, log(data_norm$baseline + 1)), id.vars = "id"),
                reshape2::melt(data.frame(id = 1:N, log(data_norm$post_surgery + 1)), id.vars = "id"), by =c("id", "variable"))



py=ggplot(data_y, aes(value.x, value.y)) +
  ggdensity::geom_hdr_lines(
    aes(color = after_stat(probs)),
    alpha = 1 #, ylim = c(0, 7), xlim = c(0,7)
  ) + labs(x = "t0", y = "t1") + scale_x_continuous(limits = c(0, 7)) + scale_y_continuous(limits = c(0, 7)) +


  theme(legend.position = "none")


colnames(data_y)[3:4] <- c("t0", "t1")
colnames(data_t)[3:4] <- c("t0", "t1")
colnames(data_l)[3:4] <- c("t0", "t1")
data_l$type = "bkg"
data_t$type = "tmr"
data_y$type = "obs"
d = data.frame((rbind(data_l, data_t, data_y)))
dev.new()
# ggplot(d, aes(t0, t1, fill = type)) +
#   geom_hdr(xlim = c(0, 8), ylim = c(0, 8)) +
#   geom_point(shape = 21)  +
#   facet_wrap(vars(type))
ggplot(transform(d, type = factor(type, levels = c("obs", "bkg", "tmr"))), aes(t0, t1, fill = type)) +
  ggdensity::geom_hdr_lines(
    aes(color = after_stat(probs)),
    alpha = 1, xlim = c(0, 8), ylim = c(0, 8)
  ) +
  facet_wrap(vars(type))
# plot histograms w/ density lines --------------------------------------------

select = sample(1:ncol(data_norm$baseline), 10)
data_melt <- reshape2::melt(data.frame(log(data_norm$baseline[,select]+ 1)))

plot_meth = ggplot2::ggplot(data_melt, aes(x = value, fill = variable)) +
  geom_histogram(aes(y = ..density..), binwidth = 0.5, alpha = 0.5, position = "identity") +
  geom_density(alpha = 0.7) +
  facet_wrap(~variable, scales = "free") +
  theme_minimal() +
  labs(x = "Value", y = "Density", title = "Simulated methylation densities - t0") +
  theme(legend.position = "none")
dev.new(); print(plot_meth)


data_melt <- reshape2::melt(data.frame(log(data_norm$post_surgery[,select] + 1)))

plot_meth = ggplot2::ggplot(data_melt, aes(x = value, fill = variable)) +
  geom_histogram(aes(y = ..density..), binwidth = 0.5, alpha = 0.5, position = "identity") +
  geom_density(alpha = 0.7) +
  facet_wrap(~variable, scales = "free") +
  theme_minimal() +
  labs(x = "Value", y = "Density", title = "Simulated methylation densities - t1") +
  theme(legend.position = "none")
dev.new(); print(plot_meth)

# j=sample(1:J, 12)
data_melt <- data.frame(rbind(reshape2::melt(data.frame(time="t0",log(data_norm$bckg[[1]][,j] + 1))), reshape2::melt(data.frame(time="t1",log(data_norm$bckg[[2]][,j] + 1)))))

plot_meth = ggplot2::ggplot(data_melt, aes(x = value, fill = time)) +
  geom_histogram(aes(y = ..density..), binwidth = 0.5, alpha = 0.5, position = "identity") +
  geom_density(alpha = 0.7) +
  theme_minimal() + facet_wrap(~variable, scales = "free") +
  labs(x = "Value", y = "Density", title = "Simulated bckg densities") +
  theme(legend.position = "bottom")
dev.new();print(plot_meth)
