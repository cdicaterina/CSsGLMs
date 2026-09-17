source(file.path(res_dir, "CSs_functions_exp2.R"))

### Figures 1S-2S
p.vals <- c(5, 10, 20)
n0 <- 200
nb.vals <- c(20, 100)
beta <- seq(-1, 1.2, length = 5)

alpha <- 0.1
eps <- 0.1
nstar_opt <- 20000
delta <- 0

gg_df_1S <- data.frame()
gg_df_2S <- data.frame()

# For nb = 20, check miscoverage every five batches. This gives the same
# checking frequency as nb = 100 without recalculating the intervals.
output_f_nb20 <- function(confseq, theta0) {
  uncov <- (confseq[, 2, ] < theta0) | (confseq[, 1, ] > theta0)
  points <- seq(1, nrow(uncov), by = 5)
  uncov_by <- uncov[points, , drop = FALSE]
  
  ave_uncov0 <- apply(uncov_by, 2,
                      function(x) cumsum(x)/seq_along(x))
  ave_uncov0[ave_uncov0 > 0] <- 1
  ave_uncov <- apply(ave_uncov0, 1, mean)
  
  list(ave_uncov = ave_uncov)
}

# Convert the four interval results into the dataframe format.
make_gg_df <- function(WaldCI, RobCSopt, RobCS, RamCS,
                       theta0, p, nb, output_fun) {
  
  outW <- output_fun(WaldCI, theta0 = theta0)
  outE <- output_fun(RobCSopt, theta0 = theta0)
  outR <- output_fun(RobCS, theta0 = theta0)
  outA <- output_fun(RamCS, theta0 = theta0)
  
  data.frame(miscov = c(outW$ave_uncov, outE$ave_uncov,
                        outR$ave_uncov, outA$ave_uncov),
             cs = c(rep("W", length(outW$ave_uncov)),
                    rep("E", length(outE$ave_uncov)),
                    rep("R", length(outR$ave_uncov)),
                    rep("A", length(outA$ave_uncov))),
             p = p, nb = nb,
             batch = c(seq_along(outW$ave_uncov),
                       seq_along(outE$ave_uncov),
                       seq_along(outR$ave_uncov),
                       seq_along(outA$ave_uncov))
  )
}

# This is the only nested loop in the script. Each result file is loaded once.
for(i in seq_along(p.vals)) {
  beta0 <- rep(beta, p.vals[i]/length(beta)) + delta
  
  for(j in seq_along(nb.vals)) {
    res_name <- paste0("resLogitBSEp", p.vals[i], "nb", nb.vals[j])
    res_file <- file.path(res_dir,
                          paste0("resLogit_exp2p", p.vals[i], "nb", nb.vals[j], ".rda"))
    
    loaded_names <- load(res_file)
    res <- get(res_name)
    
    if(nb.vals[j] == 20) {
      output_fun <- output_f_nb20
    } else {
      output_fun <- output_f
    }
    
    # Figure 1S: binary covariate, index = 2
    ind <- 2
    
    RobCS <- Robbins17_sim(res, index = ind, mu0 = 0, tau20 = 1,
                           epsilon = eps, nb = nb.vals[j], n0 = n0)$cs
    
    RobCSopt <- Robbins17opt_sim(res, index = ind, epsilon = eps,
                                 nb = nb.vals[j], n0 = n0)$cs
    
    WaldCI <- Wald_sim(res, index = ind, alpha = alpha,
                       nb = nb.vals[j], n0 = n0)$ci
    
    RamCS <- Ramdas9opt_sim(res, index = ind, epsilon = eps,
                            nb = nb.vals[j], n0 = n0, nstar = nstar_opt)$cs
    
    gg_df_1S <- rbind(gg_df_1S,
                      make_gg_df(WaldCI, RobCSopt, RobCS, RamCS,
                                 theta0 = beta0[ind], p = p.vals[i], nb = nb.vals[j],
                                 output_fun = output_fun))
    
    # Figure 2S: continuous covariate, index = p
    ind <- p.vals[i]
    
    RobCS <- Robbins17_sim(res, index = ind, mu0 = 0, tau20 = 1,
                           epsilon = eps, nb = nb.vals[j], n0 = n0)$cs
    
    RobCSopt <- Robbins17opt_sim(res, index = ind, epsilon = eps,
                                 nb = nb.vals[j], n0 = n0)$cs
    
    WaldCI <- Wald_sim(res, index = ind, alpha = alpha,
                       nb = nb.vals[j], n0 = n0)$ci
    
    RamCS <- Ramdas9opt_sim(res, index = ind, epsilon = eps,
                            nb = nb.vals[j], n0 = n0, nstar = nstar_opt)$cs
    
    gg_df_2S <- rbind(gg_df_2S,
                      make_gg_df(WaldCI, RobCSopt, RobCS, RamCS,
                                 theta0 = beta0[ind], p = p.vals[i], nb = nb.vals[j],
                                 output_fun = output_fun))
    
    rm(res, RobCS, RobCSopt, WaldCI, RamCS, output_fun)
    rm(list = loaded_names)
  }
}

save(gg_df_1S, gg_df_2S, file = "CSs_additional.rda")
