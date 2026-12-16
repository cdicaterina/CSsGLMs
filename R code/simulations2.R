### Renewable estimation for GLMs - for logit and probit links
library(MASS)
library(mvtnorm)
library(detectseparation)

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
  
  if (type == "binomial") separ[1, ] <- detect_separation(X, y, 
                                                   family = binomial("logit"))$coefficients
  if (type == "binomial_p") separ[1, ] <- detect_separation(X, y, 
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
      if (type == "binomial") separ[2, ] <- detect_separation(X, y, 
                                                         family = binomial("logit"))$coefficients
      if (type == "binomial_p") separ[2, ] <- detect_separation(X, y, 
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

###########################################################################
# Function for simulations
GLM_simul_opt <- function(Nrep, p = 2, B = 1000, nb = 1, n0 = 200, n1 = 200,
                          beta0 = rep(0, p), 
                          type = "binomial", index = 1:p, seed = 123) {
  theta0 <- beta0[index]
  set.seed(seed)
  
  errors <- 0
  which.err <- c()
  separ <- 0
  which.separ <- c()
  
  betahat_seq <- se_seq <- array(NA, dim = c(B + 1, length(index), Nrep))
  sep_seq <- array(NA, dim = c(2, length(index), Nrep))
  
  for (i in 1:Nrep) {
    if (i %% 100 == 0) print(i)
    unlink("tempdata_betaSE", recursive = TRUE)
    ### First batch (b = 1) with n_1 = 200 observations
    y <- datagenerator_in2(beta = beta0, n = c(n0, n1, rep(nb, B - 1)), p = p, B = B + 1, family = type, 
                           construct = "cs", rho = 0.5, tempdatadir = tempdatadir, seed = NA,
                           categorical = TRUE)
    
    res_seq <- tryCatch(RenewGLM_inNew(B = B + 1, tempdatadir = tempdatadir,	
                              type = type, init = NA, p = p, intercept = TRUE),
                        error = function(e) {
                          message("Iteration ", i, " failed: ", conditionMessage(e))
                          conditionMessage(e)
                        })
    if(is.character(res_seq)) {
      errors <- errors + 1
      which.err <- c(which.err, i)
      betahat_seq[, , i] <- matrix(NA, nrow = B + 1, ncol = length(index))
      se_seq[, , i] <- matrix(NA, nrow = B + 1, ncol = length(index))
      sep_seq[, , i] <- matrix(NA, nrow = 2, ncol = p)
    }
    else {
      betahat_seq[, , i] <- res_seq$out[, index, 1]
      se_seq[, , i] <- res_seq$out[, index, 2]  
      sep_seq[, , i] <- res_seq$sep[, index]
    }
    if (sum(sep_seq[2, , i]) != 0) {
      separ <- separ + 1
      which.separ <- c(which.separ, i)
    }  
  }
  
  list(betahat = betahat_seq, se = se_seq, sep = sep_seq, errors = errors, which.err = which.err,
       separ = separ, which.separ = which.separ)
}

###########################################################################

# p values (including intercept)
p.vals <- c(5, 10, 20)
nb.vals <- c(20, 100)
# N_B = 10^5 - nb + 2*n0
n0 <- n1 <- 200

beta <- seq(-1, 1.2, length = 5)

seed.sim <- 789
Nsim <- 10000

# Directory where simulated data are stored in batches
tempdatadir <- "./tempdata_betaSE"

resBSE <- list()

for(i in 1:length(p.vals)) {
  beta0 <- rep(beta, p.vals[i]/length(beta))
  ind <- 1:p.vals[i]    # intercept index is 1
  for(j in 1:length(nb.vals)) {
    print((i - 1) * 2 + j)
    resBSE[[(i - 1) * 2 + j]]  <- GLM_simul_opt(Nrep = Nsim, p = p.vals[i], B = 10^5/nb.vals[j], 
                                                  nb = nb.vals[j], n0 = n0, n1 = n1,
                                                  beta0 = beta0, type = "binomial", index = ind,
                                                  seed = seed.sim)
    save(resBSE, file = "resLogit_temp_BSE.rda")
  }
}
# For all (B + 1) batches of each simulated sample (total = Nsim):
# save estimates, SEs and separation indicator for preliminary and first batches
save(resBSE, file = "resLogit_BSE.rda")

resLogitBSEp5nb20 <- resBSE[[1]]
save(resLogitBSEp5nb20, file = "resLogit_exp2p5nb20.rda")
resLogitBSEp5nb100 <- resBSE[[2]]
save(resLogitBSEp5nb100, file = "resLogit_exp2p5nb100.rda")
resLogitBSEp10nb20 <- resBSE[[3]]
save(resLogitBSEp10nb20, file = "resLogit_exp2p10nb20.rda")
resLogitBSEp10nb100 <- resBSE[[4]]
save(resLogitBSEp10nb100, file = "resLogit_exp2p10nb100.rda")
resLogitBSEp20nb20 <- resBSE[[5]]
save(resLogitBSEp20nb20, file = "resLogit_exp2p20nb20.rda")
resLogitBSEp20nb100 <- resBSE[[6]]
save(resLogitBSEp20nb100, file = "resLogit_exp2p20nb100.rda")

