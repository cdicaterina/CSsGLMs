# Function for simulations that generate data with fixed design and one covariate
GLM_simul_opt <- function(Nrep, p = 2, B = 1000, nb = 1, n0 = 100, 
                          beta0 = rep(0, p), 
                          type = "binomial", index = 2, seed = 123) {
  set.seed(seed)
  
  mu0 <- tau20 <-  rep(NA, Nrep)
  betahat_seq <- se_seq <- array(NA, dim = c(B, length(index), Nrep))
  
  for (i in 1:Nrep) {
    if (i %% 100 == 0) print(i)
    unlink("tempdataL_dummy_cc", recursive = TRUE)
    
    # preliminary batch b = 0
    y1 <- rbinom(10^5/2 + n0/2, size = 1, prob = 0.2)
    y2 <- rbinom(10^5/2 + n0/2, size = 1, prob = 0.25)
    
    y10 <- y1[1:(n0/2)]
    y20 <- y2[1:(n0/2)]
    
    s1 <- sum(y10)
    s2 <- sum(y20)
    n1 <- n0/2
    n2 <- n0/2
    
    # continuity correction
    mu0[i] <- log(((s1 + 0.5)*(n2 - s2 + 0.5))/((n1 - s1 + 0.5)*(s2 + 0.5)))
    tau20[i] <- 1/(s1 + 0.5) + 1/(n1 - s1 + 0.5) + 1/(s2 + 0.5) + 1/(n2 - s2 + 0.5)
    
    n1 <- n2 <- s1 <- s2 <- 0
    for(l in 1:B) {
      s1 <- s1 + sum(y1[((n0/2) + 1 + (l - 1)*(nb/2)):((n0/2) + l*(nb/2))])
      s2 <- s2 + sum(y2[((n0/2) + 1 + (l - 1)*(nb/2)):((n0/2) + l*(nb/2))])
      n1 <- n1 + nb/2
      n2 <- n2 + nb/2
      betahat_seq[l, 1, i] <- log(((s1 + 0.5)*(n2 - s2 + 0.5))/((n1 - s1 + 0.5)*(s2 + 0.5)))
      se_seq[l, 1, i] <- sqrt(1/(s1 + 0.5) + 1/(n1 - s1 + 0.5) + 1/(s2 + 0.5) + 1/(n2 - s2 + 0.5))
    }
  }
  list(mu0 = mu0, tau20 = tau20, betahat = betahat_seq, se = se_seq)
}


# p = 2 (including intercept)
p.vals <- 2
n0 <- 200
nb.vals <- c(2, 20, 100)
theta1 <- 0.2
theta2 <- 0.25
# true parameter value for x_1
beta <- log((theta1 * (1 - theta2))/(theta2 * (1 - theta1)))

seed.sim <- 321
Nsim <- 10000
# Directory where simulated data are stored in batches
tempdatadir <- "./tempdataL_dummy_cc"

resLog_exp1 <- list()

for(i in 1:length(p.vals)) {
  beta0 <- c(1, beta)
  ind <- 2
  for(j in 1:length(nb.vals)) {
    if(nb.vals[j] == 2) {
      resLog_exp1[[(i - 1) * 2 + j]]  <- GLM_simul_opt(Nrep = Nsim, p = p.vals[i], B = 10^5/nb.vals[j]/2, 
                                                       nb = nb.vals[j], n0 = n0,
                                                       beta0 = beta0, type = "binomial", index = ind,
                                                       seed = seed.sim)
    }
    else resLog_exp1[[(i - 1) * 2 + j]]  <- GLM_simul_opt(Nrep = Nsim, p = p.vals[i], B = 10^5/nb.vals[j], 
                                                          nb = nb.vals[j], n0 = n0,
                                                          beta0 = beta0, type = "binomial", index = ind,
                                                          seed = seed.sim)
    
    save(resLog_exp1, file = "resLogit_exp1.rda")
  }
}

save(resLog_exp1, file = "resLogit_exp1.rda")

resLogit_exp1_nb2 <- resLog_exp1[[1]]
save(resLogit_exp1_nb2, file = "resLogit_exp1_nb2.rda")
resLogit_exp1_nb20 <- resLog_exp1[[2]]
save(resLogit_exp1_nb20, file = "resLogit_exp1_nb20.rda")
resLogit_exp1_nb100 <- resLog_exp1[[3]]
save(resLogit_exp1_nb100, file = "resLogit_exp1_nb100.rda")
