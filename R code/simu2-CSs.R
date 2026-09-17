source(file.path(res_dir, "CSs_functions_exp2.R"))

## Figures 1, 4-8
p.vals <- c(5, 10, 20)
ind.p <- 3  # p = 20 for Figure 1

n0 <- 200
nb.vals <- c(20, 100)
ind.nb <- 1  # nb = 20 for Figure 1

beta <- seq(-1, 1.2, length = 5)

alpha <- 0.1
eps <- 0.1
nstar_opt <- 20000
IDsim <- 123  # simulated sample used in Figure 1

gg_df1 <- data.frame()
gg_df4 <- data.frame()
gg_df5 <- data.frame()
gg_df6 <- data.frame()
gg_df7 <- data.frame()
gg_df8 <- data.frame()

# Convert the four interval results into the dataframe format
make_gg_df <- function(WaldCI, RobCSopt, RobCS, RamCS, theta0, p, nb) {
  outW <- output_f(WaldCI, theta0 = theta0)
  outE <- output_f(RobCSopt, theta0 = theta0)
  outR <- output_f(RobCS, theta0 = theta0)
  outA <- output_f(RamCS, theta0 = theta0)
  
  data.frame(miscov = c(outW$ave_uncov, outE$ave_uncov,
                        outR$ave_uncov, outA$ave_uncov),
             cs = c(rep("W", length(outW$ave_uncov)),
                    rep("E", length(outE$ave_uncov)),
                    rep("R", length(outR$ave_uncov)),
                    rep("A", length(outA$ave_uncov))),
             p = p, nb = nb, batch = c(seq_along(outW$ave_uncov),
                                       seq_along(outE$ave_uncov),
                                       seq_along(outR$ave_uncov),
                                       seq_along(outA$ave_uncov))
  )
}

for(i in seq_along(p.vals)) {
  beta0 <- rep(beta, p.vals[i]/length(beta))
  
  for(j in seq_along(nb.vals)) {
    res_name <- paste0("resLogitBSEp", p.vals[i], "nb", nb.vals[j])
    res_file <- file.path(res_dir,
                          paste0("resLogit_exp2p", p.vals[i], "nb", nb.vals[j], ".rda"))
    
    loaded_names <- load(res_file)
    res <- get(res_name)
    
    # Figures 4 and 5: binary covariate, index = 2
    ind <- 2
    
    RobCS <- Robbins17_sim(res, index = ind, mu0 = 0, tau20 = 1,
                           epsilon = eps, nb = nb.vals[j], n0 = n0)$cs
    
    RobCSopt <- Robbins17opt_sim(res, index = ind, epsilon = eps,
                                 nb = nb.vals[j], n0 = n0)$cs
    
    WaldCI <- Wald_sim(res, index = ind, alpha = alpha,
                       nb = nb.vals[j], n0 = n0)$ci
    
    RamCS <- Ramdas9opt_sim(res, index = ind, epsilon = eps,
                            nb = nb.vals[j], n0 = n0, nstar = nstar_opt)$cs
    
    # Figure 1: use one simulation for p = 20 and nb = 20.
    # The intervals above are reused, so no additional calculation is needed.
    if(i == ind.p && j == ind.nb) {
      theta01 <- beta0[ind]
      
      outW <- list(lb = WaldCI[, 1, IDsim], ub = WaldCI[, 2, IDsim])
      outE <- list(lb = RobCSopt[, 1, IDsim], ub = RobCSopt[, 2, IDsim])
      outR <- list(lb = RobCS[, 1, IDsim], ub = RobCS[, 2, IDsim])
      outA <- list(lb = RamCS[, 1, IDsim], ub = RamCS[, 2, IDsim])
      
      gg_df1 <- rbind(gg_df1, data.frame(
        low.b = c(outW$lb, outE$lb, outR$lb, outA$lb),
        up.b = c(outW$ub, outE$ub, outR$ub, outA$ub),
        cs = c(rep("W", length(outW$lb)),
               rep("E", length(outE$lb)),
               rep("R", length(outR$lb)),
               rep("A", length(outA$lb))),
        p = p.vals[i], nb = nb.vals[j],
        batch = c(seq_along(outW$lb), seq_along(outE$lb),
                  seq_along(outR$lb), seq_along(outA$lb))
      ))
    }
    
    gg_df4 <- rbind(gg_df4, make_gg_df(WaldCI, RobCSopt, RobCS, RamCS,
                                       theta0 = beta0[ind], p = p.vals[i], nb = nb.vals[j]))
    
    gg_df5 <- rbind(gg_df5, make_gg_df(WaldCI, RobCSopt, RobCS, RamCS,
                                       theta0 = beta0[ind] - 0.1, p = p.vals[i], nb = nb.vals[j]))
    
    # Figures 6, 7 and 8: continuous covariate, index = p
    ind <- p.vals[i]
    
    RobCS <- Robbins17_sim(res, index = ind, mu0 = 0, tau20 = 1,
                           epsilon = eps, nb = nb.vals[j], n0 = n0)$cs
    
    RobCSopt <- Robbins17opt_sim(res, index = ind, epsilon = eps,
                                 nb = nb.vals[j], n0 = n0)$cs
    
    WaldCI <- Wald_sim(res, index = ind, alpha = alpha, 
                       nb = nb.vals[j], n0 = n0)$ci
    
    RamCS <- Ramdas9opt_sim(res, index = ind, epsilon = eps,
                            nb = nb.vals[j], n0 = n0, nstar = nstar_opt)$cs
    
    gg_df6 <- rbind(gg_df6, make_gg_df(WaldCI, RobCSopt, RobCS, RamCS,
                                       theta0 = beta0[ind], p = p.vals[i], nb = nb.vals[j]))
    
    gg_df7 <- rbind(gg_df7, make_gg_df(WaldCI, RobCSopt, RobCS, RamCS,
                                       theta0 = beta0[ind] + 0.6, p = p.vals[i], nb = nb.vals[j]))
    
    gg_df8 <- rbind(gg_df8, make_gg_df(WaldCI, RobCSopt, RobCS, RamCS,
                                       theta0 = beta0[ind] - 0.2, p = p.vals[i], nb = nb.vals[j]))
    
    rm(res, RobCS, RobCSopt, WaldCI, RamCS)
    rm(list = loaded_names)
  }
}

save(gg_df1, gg_df4, gg_df5, gg_df6, gg_df7, gg_df8,
     file = "CSs_simu2.rda")