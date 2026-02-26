# Load necessary libraries
library(ggplot2)
library(reshape2)
library(viridis)  # For magma color palette
library(dplyr)
library(pROC)
# or after running data_sim.R
source("scripts/data_sim.R")

# simulations -------------------------------------------------------------
check0 =  data.frame(pi_2rho=res$res_2rho$pi[,1],
                     pi_1rho=res$res_1rho$pi[,1],
                     pi_0rho=res$res_0rho$pi[,1],
                     pi_2rho_mut3 = res$res_2rho_mut3$pi[,1],
                     pi_1rho_mut3 = res$res_1rho_mut3$pi[,1],
                     pi_0rho_mut3 = res$res_0rho_mut3$pi[,1],
                     pi_2rho_mut3_mul15 = res$res_2rho_mut3_mul15$pi[,1],
                     pi_1rho_mut3_mul15 = res$res_1rho_mut3_mul15$pi[,1],
                     pi_0rho_mut3_mul15 = res$res_0rho_mut3_mul15$pi[,1])

check1 =  data.frame(pi_2rho=res$res_2rho$pi[,2],
                     pi_1rho=res$res_1rho$pi[,2],
                     pi_0rho=res$res_0rho$pi[,2],
                     pi_2rho_mut3 = res$res_2rho_mut3$pi[,2],
                     pi_1rho_mut3 = res$res_1rho_mut3$pi[,2],
                     pi_0rho_mut3 = res$res_0rho_mut3$pi[,2],
                     pi_2rho_mut3_mul15 = res$res_2rho_mut3_mul15$pi[,2],
                     pi_1rho_mut3_mul15 = res$res_1rho_mut3_mul15$pi[,2],
                     pi_0rho_mut3_mul15 = res$res_0rho_mut3_mul15$pi[,2])


par(mfrow = c(2,3))

plot_pretty <- function(true, est, title, xlim, ylim, first = TRUE, second = TRUE) {
  plot(true, est,
       main = title,
       xlab = ifelse(second, "True", ""), ylab = ifelse(first, "Estimated", ""),
       xlim = xlim, ylim = ylim,
       col = adjustcolor(mpalette[2], 0.6),
       pch = 19, cex = 1.1,
       xaxt = "n", yaxt = "n", bty = "l")
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, lwd = 0, lwd.ticks = 1)
  abline(0, 1, col = "black", lwd = 0.9, lty = 2)
  grid(col = "gray85", lty = "dotted")
}
plot_pretty(p_0, res_0rho$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_0rho$pi[,1]), rmsqe(res_0rho$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE, first = FALSE)
plot_pretty(p_0, res_1rho$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_1rho$pi[,1]), rmsqe(res_1rho$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE, first = FALSE)
plot_pretty(p_0, res_2rho$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_2rho$pi[,1]), rmsqe(res_2rho$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE)
plot_pretty(p_1, res_0rho$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_0rho$pi[,2]), rmsqe(res_0rho$pi[,2], p_1)),
            c(0,0.1), c(0,0.1), first=FALSE)
plot_pretty(p_1, res_1rho$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_1rho$pi[,2]), rmsqe(res_1rho$pi[,2], p_1)),
            c(0,0.1), c(0,0.1), first = FALSE)
plot_pretty(p_1, res_2rho$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_2rho$pi[,2]), rmsqe(res_2rho$pi[,2], p_1)),
            c(0,0.1), c(0,0.1))

plot_pretty(p_0, res_0rho_mut3$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_0rho_mut3$pi[,1]), rmsqe(res_0rho_mut3$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE, first = FALSE)
plot_pretty(p_0, res_1rho_mut3$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_1rho_mut3$pi[,1]), rmsqe(res_1rho_mut3$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE, first = FALSE)
plot_pretty(p_0, res_2rho_mut3$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_2rho_mut3$pi[,1]), rmsqe(res_2rho_mut3$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE)
plot_pretty(p_1, res_0rho_mut3$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_0rho_mut3$pi[,2]), rmsqe(res_0rho_mut3$pi[,2], p_1)),
            c(0,0.1), c(0,0.1), first=FALSE)
plot_pretty(p_1, res_1rho_mut3$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_1rho_mut3$pi[,2]), rmsqe(res_1rho_mut3$pi[,2], p_1)),
            c(0,0.1), c(0,0.1), first = FALSE)
plot_pretty(p_1, res_2rho_mut3$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_2rho_mut3$pi[,2]), rmsqe(res_2rho_mut3$pi[,2], p_1)),
            c(0,0.1), c(0,0.1))

plot_pretty(p_0, res_0rho_mut3_mul15$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_0rho_mut3_mul15$pi[,1]), rmsqe(res_0rho_mut3_mul15$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE, first = FALSE)
plot_pretty(p_0, res_1rho_mut3_mul15$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_1rho_mut3_mul15$pi[,1]), rmsqe(res_1rho_mut3_mul15$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE, first = FALSE)
plot_pretty(p_0, res_2rho_mut3_mul15$pi[,1],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_0, res_2rho_mut3_mul15$pi[,1]), rmsqe(res_2rho_mut3_mul15$pi[,1], p_0)),
            c(0,0.8), c(0,0.8), second = FALSE)
plot_pretty(p_1, res_0rho_mut3_mul15$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_0rho_mut3_mul15$pi[,2]), rmsqe(res_0rho_mut3_mul15$pi[,2], p_1)),
            c(0,0.1), c(0,0.1), first=FALSE)
plot_pretty(p_1, res_1rho_mut3_mul15$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_1rho_mut3_mul15$pi[,2]), rmsqe(res_1rho_mut3_mul15$pi[,2], p_1)),
            c(0,0.1), c(0,0.1), first = FALSE)
plot_pretty(p_1, res_2rho_mut3_mul15$pi[,2],
            sprintf("Cor = %.3f | RMSE=%.3f", cor(p_1, res_2rho_mut3_mul15$pi[,2]), rmsqe(res_2rho_mut3_mul15$pi[,2], p_1)),
            c(0,0.1), c(0,0.1))

# real data ---------------------------------------------------------------


