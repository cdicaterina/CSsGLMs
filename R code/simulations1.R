### Renewable estimation for GLMs - logit and probit links
library(MASS)
library(mvtnorm)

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
  for(b in 1:B) {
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
    
    betahat_old <- betahat
    
    if (b == 1) {
      if (type == "binomial") sep <- detect_separation(X, y, 
                                                       family = binomial("logit"))$coefficients
      if (type == "binomial_p") sep <- detect_separation(X, y, 
                                                         family = binomial("probit"))$coefficients
    }
    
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
  list(out = out, n_batches = n_batches, sep = sep)
}

cp <- function(X, y, w) {
  if (length(y) == 1) H <- w*crossprod(X, X)
  else H <- crossprod(sqrt(w)*X)
}

invlink <- function(X, beta, type) {
  if (length(beta) == 1) eta <- X*beta
  else eta <- drop(X %*% beta) 
  if(type == "gaussian") out <- eta
  # if(type == "binomial") out <- exp(eta)/(1 + exp(eta))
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

#################################################################################
# Function for simulations that generate data with fixed design and one covariate
GLM_simul_opt <- function(Nrep, p = 2, B = 1000, nb = 1, n0 = 100, 
                          beta0 = rep(0, p), 
                          type = "binomial", index = 2, seed = 123) {
  set.seed(seed)
  
  mu0 <- tau20 <-  rep(NA, Nrep)
  betahat_seq <- se_seq <- array(NA, dim = c(B + 1, length(index), Nrep))
  
  for (i in 1:Nrep) {
    if (i %% 100 == 0) print(i)
    unlink("tempdata", recursive = TRUE)
    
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
    for(l in 1:(B + 1)) {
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
