### Functions to obtain CSs

## Simulation experiment 2
## n0 can be larger than or equal to n0sim; in the paper: n0 = n0sim = 200

# MCS
Robbins17_sim <- function(results, index, mu0 = 0, tau20 = 1, epsilon = 0.20, nb, n0, n0sim = 200) { 
  betahat_seq <- results$betahat[, index, ]
  v2n <- (results$se[, index, ])^2
  
  B <- nrow(betahat_seq)
  Nsim <- ncol(betahat_seq)
  
  out_seq <- array(NA, dim = c(B, 2, Nsim))
  dn <- sqrt(v2n* (log((tau20 + v2n) / v2n) + (betahat_seq - mu0)^2 / (tau20 + v2n) - 
                     2 * log(epsilon)))
  
  out_seq[, 1, ] <- betahat_seq - dn
  out_seq[, 2, ] <- betahat_seq + dn
  
  init_b <- 1 + (n0 - n0sim)/nb 
  
  list(cs = out_seq[-(1:init_b), ,])
}

# EMCS
Robbins17opt_sim <- function(results, index, epsilon = 0.20, nb, n0, n0sim = 200) { 
  init_b <- 1 + (n0 - n0sim)/nb
  
  mu0 <- as.vector(results$betahat[init_b, index, ])
  tau20 <- as.vector((results$se[init_b, index, ])^2)
  
  betahat_seq <- results$betahat[, index, ]
  v2n <- (results$se[, index, ])^2
  
  B <- nrow(betahat_seq)
  Nsim <- ncol(betahat_seq)
  
  mu0m <- matrix(rep(mu0, B), nrow = B, byrow = TRUE)
  tau20m <- matrix(rep(tau20, B), nrow = B, byrow = TRUE)
  
  out_seq <- array(NA, dim = c(B, 2, Nsim))
  dn <- sqrt(v2n * (log((tau20m + v2n) / v2n) + 
                      (betahat_seq - mu0m)^2 / (tau20m + v2n) - 
                      2 * log(epsilon)))
  
  out_seq[, 1, ] <- betahat_seq - dn
  out_seq[, 2, ] <- betahat_seq + dn
  
  list(cs = out_seq[-(1:init_b), ,])
}

# WALD
Wald_sim <- function(results, index, alpha = 0.05, nb, n0, n0sim = 200) { 
  init_b <- 1 + (n0 - n0sim)/nb
  
  betahat_seq <- results$betahat[, index, ]
  v2n <- (results$se[, index, ])^2
  
  B <- nrow(betahat_seq)
  Nsim <- ncol(betahat_seq)
  
  out_wald <- array(NA, dim = c(B, 2, Nsim))
  dn_std <- sqrt(v2n) * qnorm(1 - alpha/2)
  out_wald[, 1, ] <- betahat_seq - dn_std
  out_wald[, 2, ] <- betahat_seq + dn_std
  
  list(ci = out_wald[-(1:init_b), ,])
}

# rho star for AMCS
rho_tuned <- function(nstar, eps = 0.10) {
  f0 <- function(rho) {
    log((nstar + rho)/(eps^2 * rho)) - nstar/rho
  }
  rhostar <- uniroot(f0, c(1e-3, 10^5))$root
  return(rhostar)
}

# AMCS
Ramdas9opt_sim <- function(results, nb, n0, n0sim = 200, nstar = 1000, index,
                           epsilon = 0.20) { 
  init_b <- 1 + (n0 - n0sim)/nb
  
  betahat_seq <- results$betahat[, index, ]
  se <- (results$se[, index, ])
  
  B <- nrow(betahat_seq)
  Nsim <- ncol(betahat_seq)
  
  out_seq <- array(NA, dim = c(B, 2, Nsim))
  
  n_vec <- c(n0, rep(nb, B - 1))
  sum_n <- cumsum(n_vec)
  
  rhostar <- rho_tuned(nstar = nstar, eps = epsilon)
  dn <- se * sqrt(sum_n) * sqrt(((sum_n + rhostar)/sum_n^2) * 
                                  log((sum_n + rhostar)/(rhostar * epsilon^2)))
  
  out_seq[, 1, ] <- betahat_seq - dn
  out_seq[, 2, ] <- betahat_seq + dn
  
  list(cs = out_seq[-(1:init_b), ,])
}

## Compute miscoverage probability
output_f <- function(confseq, theta0) {
  Nsim <- dim(confseq)[3]
  
  uncov <- ((confseq[, 2, ] < theta0) | (confseq[, 1, ] > theta0))
  cummax_inf <- apply(confseq[, 1, ], 2, cummax)
  cummin_sup <- apply(confseq[, 2, ], 2, cummin)
  incomp <- cummax_inf > cummin_sup
  
  ave_incomp <- apply(incomp, 1, mean)
  ave_uncov0 <- apply(uncov, 2, function(x) cumsum(x) / (1:length(x)))
  ave_uncov0[ave_uncov0 > 0] <- 1
  ave_uncov <- apply(ave_uncov0, 1, mean)
  ave_length <- apply(confseq[, 2, ] - confseq[, 1, ], 1, mean)
  
  list(ave_incomp = ave_incomp, ave_uncov = ave_uncov, ave_length = ave_length)
}