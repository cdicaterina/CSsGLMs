source(file.path(res_dir, "CSs_functions_exp1.R"))

## Figures 2-3
n0 <- 200
nb.vals <- c(2, 20, 100)
theta1 <- 0.2
theta2 <- 0.25
# true parameter value for x_1
beta0 <- log((theta1 * (1 - theta2))/(theta2 * (1 - theta1)))
# alternative parameter value for x_1
beta1 <- -0.45
# unique covariate with index = 1
ind <- 1    
# set other parameters
alpha <- eps <- 0.10
nstar_opt <- c(10^4, 10^4 * 2, 10^4 * 2) # optimized for size

gg_df2 <- data.frame()
gg_df3 <- data.frame()

for(j in 1:length(nb.vals)) {
  load(file = paste("resLogit_exp1_nb", 
                    nb.vals[j], ".rda", sep = ""))
  res <- eval(str2lang(paste("resLogit_exp1_nb", nb.vals[j], sep = "")))
  rm(list = paste("resLogit_exp1_nb", nb.vals[j], sep = ""))
  
  WaldCI <- Wald_sim(res, index = ind, alpha = alpha)$ci
  outW0 <- output_f(WaldCI, theta0 = beta0)
  outW <- output_f(WaldCI, theta0 = beta1)
  rm(WaldCI)
  
  RobCSopt <- Robbins17opt_sim(res, index = ind, epsilon = eps)$cs
  outE0 <- output_f(RobCSopt, theta0 = beta0)
  outE <- output_f(RobCSopt, theta0 = beta1)
  rm(RobCSopt)
  
  RobCS <- Robbins17_sim(res, index = ind, mu0 = 0, tau20 = 1, epsilon = eps)$cs
  outR0 <- output_f(RobCS, theta0 = beta0)
  outR <- output_f(RobCS, theta0 = beta1)
  rm(RobCS)
  
  RamCS <- Ramdas9opt_sim(res, nb = nb.vals[j], n0 = n0, nstar = nstar_opt[j], index = ind,
                          epsilon = eps)$cs   
  outA0 <- output_f(RamCS, theta0 = beta0)
  outA <- output_f(RamCS, theta0 = beta1)
  rm(RamCS)
  gg_df2 <- rbind(gg_df2, data.frame(miscov = c(outW0$ave_uncov, outE0$ave_uncov, outR0$ave_uncov, 
                                              outA0$ave_uncov), cs = c(rep("W", length(outW$ave_uncov)), rep("E", length(outE$ave_uncov)),
                                                                      rep("R", length(outR$ave_uncov)), rep("A", length(outA$ave_uncov))), 
                                   nb = nb.vals[j], batch = rep(1:length(outW0$ave_uncov), times = 4)))
  rm(outW0, outE0, outA0, outR0)
  
  gg_df3 <- rbind(gg_df3, data.frame(miscov = c(outW$ave_uncov, outE$ave_uncov, outR$ave_uncov, 
                                              outA$ave_uncov), cs = c(rep("W", length(outW$ave_uncov)), rep("E", length(outE$ave_uncov)),
                                                                      rep("R", length(outR$ave_uncov)), rep("A", length(outA$ave_uncov))), 
                                   nb = nb.vals[j], batch = rep(1:length(outW$ave_uncov), times = 4)))
  rm(outW, outE, outA, outR, res)
}

save(gg_df2, gg_df3, file = "CSs_simu1.rda")
