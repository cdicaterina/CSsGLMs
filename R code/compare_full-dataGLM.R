##### Comparison with full-data GLM estimation
library(MASS)
library(mvtnorm)
library(detectseparation)
library(peakRAM)

# Function to generate data
datagenerator_in2 <- function(beta, n, p, B, family, construct, rho, 
                              tempdatadir, categorical = FALSE, seed = NA) {
  if(length(n) != 1 & length(n) != B){ stop("n must be a number or a vector of length B.") }
  if(!is.na(seed)) { set.seed(seed) }
  if(length(n) == 1) { n <- rep(n, B) } # same sample size
  
  dir.create(tempdatadir)
  for(b in 1:B) {
    if(construct == 'ind') { Sigma<- diag(rep(1, p - 1)) }
    if(construct == 'cs') { Sigma <- matrix(rho, p - 1, p - 1); diag(Sigma) <- 1 }
    if(construct == 'ar1') { Sigma <- rho^(abs(outer(1:(p - 1), 1:(p - 1), "-"))) }
    X <- mvrnorm(n = n[b], mu = rep(0, p - 1), Sigma = Sigma/200)
    # first half of the X categorical
    if(categorical == TRUE) {
      first <- 1:round((p - 1)/2)
      X[, first] <- (X[, first] > 0)
    }
    
    if(n[b] == 1) X <- matrix(c(1, X), nrow = 1)
    else X <- cbind(1, X)
    
    if(family == "gaussian") { y <- X %*% beta + rnorm(n[b]) }
    if(family == "binomial") { y <- rbinom(n = n[b], size = 1, prob = exp(X %*% beta)/(exp(X %*% beta) + 1)) }
    if(family == "binomial_p") { y <- rbinom(n = n[b], size = 1, prob = pnorm(X %*% beta)) }
    if(family == "poisson") { y <- rpois(n = n[b], lambda = exp(X %*% beta )) }
    X <- X[, -1]
    
    save(y, X, file = paste(tempdatadir, "/Simdata", b, ".RData", sep = ""))
  }
}

# Renewable estimation algorithm
RenewGLM_inNew <- function(B, tempdatadir, type, init = NA, p, 
                           intercept = TRUE, maxit = 100) {
  out <- array(NA, dim = c(B, p, 2))
  sum2 <- diag(0, p, p)
  s <- 0
  phi <- 0
  tol <- 1e-6
  max_iter <- maxit
  
  if(is.na(init)) init <- rep(0, p)
  betahat <- init
  
  n_batches <- rep(0, B)
  separ <- matrix(NA, nrow = 2, ncol = p)
  
  ###  Preliminary batch b = 0
  load(paste(tempdatadir, "/Simdata", 1, ".RData", sep = ""))
  
  n_batches[1] <- length(y)
  if(intercept == TRUE) {
    if(p == 2) X <- cbind(1, X)
    else {
      if(is.matrix(X)) X <- cbind(1, X)
      else X <- matrix(c(1, X), nrow = 1)
    }
  }
  
  if (type == "binomial") separ[1, ] <- detectseparation::detect_separation(X, y, 
                                                          family = binomial("logit"))$coefficients
  if (type == "binomial_p") separ[1, ] <- detectseparation::detect_separation(X, y, 
                                                            family = binomial("probit"))$coefficients
  
  fit_b0 <- glm(y ~ X, family = type)
  out[1, , 1] <- summary(fit_b0)$coefficients[, 1]
  out[1, , 2] <- summary(fit_b0)$coefficients[, 2]
  
  ####
  
  for(b in 2:B) {
    X <- y <- NULL
    load(paste(tempdatadir, "/Simdata", b, ".RData", sep = ""))
    n_batches[b] <- length(y)
    if(intercept == TRUE) {
      if(p == 2) X <- cbind(1, X)
      else {
        if(is.matrix(X)) X <- cbind(1, X)
        else X <- matrix(c(1, X), nrow = 1)
      }
    }
    
    if(b == 2) {
      if (type == "binomial") separ[2, ] <- detectseparation::detect_separation(X, y, 
                                                              family = binomial("logit"))$coefficients
      if (type == "binomial_p") separ[2, ] <- detectseparation::detect_separation(X, y, 
                                                                family = binomial("probit"))$coefficients
    }
    
    betahat_old <- betahat
    
    # record W in a list form rather than a matrix to simplify calculation
    W <- invlinkdiv(X, betahat_old, type = type)
    H <- cp(X, y, W)
    
    U <- chol(sum2 + H)
    L <- t(U)
    
    for (r in 1:max_iter) {
      g_0 <- t(crossprod((y - invlink(X, betahat, type)), X))
      g_1 <- -t(crossprod((betahat - betahat_old), sum2))
      g <- g_0 + g_1 
      
      d_beta <- backsolve(U, forwardsolve(L, g))
      df_beta <- crossprod(g, d_beta)
      if(abs(df_beta) < tol) break
      else betahat <- betahat + d_beta
    }
    out[b, , 1] <- betahat
    
    if(type == "gaussian") {
      s <- s + length(y)
      phi <-(s - length(y) - p)/(s - p)*phi + 1/(s - p)*t(betahat_old) %*%
        sum2 %*% (betahat_old - betahat) + t(y) %*% (y - X %*% betahat)/(s - p)
    }
    
    W <- invlinkdiv(X, betahat, type = type)
    H_new <- cp(X, y, W)
    sum2 <- sum2 + H_new
    
    if (type == "gaussian") sd <- sqrt(diag(solve(sum2))*phi)
    else sd <- sqrt(diag(solve(sum2)))
    out[b, , 2] <- sd
    
  }
  
  pvalue <- 2*pnorm(-abs(betahat)/sd)
  result <- cbind(betahat = betahat, sd = sd, pvalue = pvalue)
  colnames(result) <- c("Estimates", "Std. Errors", "p-values")
  list(out = out, n_batches = n_batches, sep = separ)
}

cp <- function(X, y, w) {
  if (length(y) == 1) H <- w*crossprod(X, X)
  else H <- crossprod(sqrt(w)*X)
}

invlink <- function(X, beta, type) {
  if (length(beta) == 1) eta <- X*beta
  else eta <- drop(X %*% beta) 
  if(type == "gaussian") out <- eta
  if(type == "binomial") out <- 1/(1 + exp(-eta))
  if(type == "binomial_p") out <- pnorm(eta)
  if(type == "poisson") out <- exp(eta)
  out
}

invlinkdiv <- function(X, beta, type) {
  if (length(beta) == 1) eta <- X*beta
  else eta <- drop(X %*% beta)
  if(type == "gaussian") out <- 1
  if(type == "binomial") out <- (1/(1 + exp(-eta))) * (1/(1 + exp(eta)))
  if(type == "binomial_p") out <- exp(2*dnorm(eta, log = TRUE) - pnorm(eta, log = TRUE) -
                                        pnorm(eta, lower.tail = FALSE, log = TRUE))
  if(type == "poisson") out <- exp(eta)
  out
}

# Functions for computing AMCS
# rho star for AMCS
rho_tuned <- function(nstar, eps = 0.10) {
  f0 <- function(rho) {
    log((nstar + rho)/(eps^2 * rho)) - nstar/rho
  }
  rhostar <- uniroot(f0, c(1e-3, 10^5))$root
  return(rhostar)
}

# AMCS for one coefficient in one dataset
Ramdas9opt <- function(results, nb, n0 = 200, n1 = 200, nstar = 20000,
                           epsilon = 0.20) { 
  betahat_seq <- results$betahat
  se <- results$se
  
  B <- length(betahat_seq)
  
  out_seq <- matrix(NA, nrow = B, ncol = 2)
  
  n_vec <- c(n0, n1, rep(nb, B - 2))
  sum_n <- cumsum(n_vec)
  
  rhostar <- rho_tuned(nstar = nstar, eps = epsilon)
  dn <- se * sqrt(sum_n) * sqrt(((sum_n + rhostar)/sum_n^2) * 
                                  log((sum_n + rhostar)/(rhostar * epsilon^2)))
  
  out_seq[, 1] <- betahat_seq - dn
  out_seq[, 2] <- betahat_seq + dn
  
  list(cs = out_seq[-1, ])
}

###########################################################################
# Renewable estimation
GLM_simul_opt <- function(y, p = 2, B = 1000, nb = 1, n0 = 200, n1 = 200,
                          beta0 = rep(0, p), dir = tempdatadir, nstar_opt = 20000,
                          type = "binomial", index = 1:p, eps = 0.1) {
  theta0 <- beta0[index]
  
  betahat_seq <- se_seq <- matrix(NA, nrow = B + 1, ncol = length(index))
    
    res_seq <- RenewGLM_inNew(B = B + 1, tempdatadir = dir,	
                              type = type, init = NA, p = p, intercept = TRUE)
    
    betahat_seq <- res_seq$out[, index, 1]
    se_seq <- res_seq$out[, index, 2]  
    sep <- res_seq$sep
  
  res <- list(betahat = betahat_seq, se = se_seq, sep = sep)
  
  RamCS <- Ramdas9opt(res, epsilon = eps,
                          nb = nb, n0 = n0, n1 = n1, nstar = nstar_opt)$cs
}

###### Full-data GLM fit
GLM_full <- function(y, p = 2, B = 1000, nb = 1, n0 = 200, 
                          beta0 = rep(0, p), dir = tempdatadir, nstar_opt = 20000,
                     type = "binomial", index = 1:p, eps = 0.1) {
  theta0 <- beta0[index]
  
    y_all <- c()
    X_all <- NULL
    
    betahatGLM <- seGLM <- rep(NA, B + 1)
    for(b in 1:(B + 1)) {
      load(paste(dir, "/Simdata", b, ".RData", sep = ""))
      if(is.matrix(X) == FALSE) X <- matrix(X, nrow = length(X))
      y_all <- c(y_all, y)
      X_all <- rbind(X_all, X)
      fit_all <- glm(y_all ~ X_all, family = type)
      betahatGLM[b] <- summary(fit_all)$coefficients[index, 1]
      seGLM[b] <- summary(fit_all)$coefficients[index, 2]
    }
  
  res <- list(betahat = betahatGLM, se = seGLM)
  
  RamCS <- Ramdas9opt(res, epsilon = eps, n1 = n1,
                          nb = nb, n0 = n0, nstar = nstar_opt)$cs
}


###########################################################################
#######
## Comparison
#######

Nrep <- 5

p.vals <- c(5, 10, 20)
nb.vals <- c(20, 100)
# p.vals <- 5
# nb.vals <- 100
n0 <- n1 <- 200

beta <- seq(-1, 1.2, length = 5)

seed.sim <- 789

# Directory where simulated data are stored in batches
tempdatadir <- "./tempdata_betaSE"

output <- list()
for(i in 1:length(p.vals)) {
  beta0 <- rep(beta, p.vals[i]/length(beta))
  ind <- 2    # one coefficient only: binary covariate     # p.vals[i] if continuous
  # ind <- p.vals[i]  # if continuous
  p <- p.vals[i]
  for(j in 1:length(nb.vals)) {
    nb <- nb.vals[j]
    B <- 10^5/nb.vals[j]
    set.seed(seed.sim)
    measures_renew <- measures_full <- data.frame()
    for(rep in 1:Nrep) {
      print(rep)
      unlink("tempdata_betaSE", recursive = TRUE)
      y <- datagenerator_in2(beta = beta0, n = c(n0, n1, rep(nb, B - 1)), p = p, B = B + 1, family = "binomial", 
                         construct = "cs", rho = 0.5, tempdatadir = tempdatadir, seed = NA,
                         categorical = TRUE)
      
      measures_renew <- rbind(measures_renew, peakRAM::peakRAM(GLM_simul_opt(y, p = p, B = B, nb = nb, n0 = n0, 
                                                       beta0 = beta0, dir = tempdatadir,
                                                       type = "binomial", index = ind)))
      measures_full <- rbind(measures_full, peakRAM::peakRAM(GLM_full(y, p = p, B = B, nb = nb, n0 = n0, 
                                                            beta0 = beta0, dir = tempdatadir,
                                                            type = "binomial", index = ind)))
    }
    perf_renew <- rbind(apply(measures_renew[, -1], 2, mean), apply(measures_renew[, -1], 2, median))
    perf_full <- rbind(apply(measures_full[, -1], 2, mean), apply(measures_full[, -1], 2, median))
    output[[(i - 1) * 2 + j]] <- list(p = p.vals[i], nb = nb.vals[j], Nrep = Nrep, coef.index = ind,
                                      perf_renew = perf_renew, perf_full = perf_full)
  }
}

save(output, file = "comparison.rda")

