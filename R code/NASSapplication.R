##############################################################
###  National Automotive Sampling System data (NASS data)  ###
##############################################################
library(haven)
res_dir <- "~/Desktop/uniVr/SAVI/Supplementary/CSsGLMs_code+results"

acc <- oa <- gv <- data.frame()

for (i in 2009:2015) {
  ACC0 <- read_sas(paste0(res_dir, "/NASS/", i, "/accident.sas7bdat"))
  OA   <- read_sas(paste0(res_dir, "/NASS/", i, "/oa.sas7bdat"))
  GV   <- read_sas(paste0(res_dir, "/NASS/", i, "/gv.sas7bdat"))
  
  acc_i <- ACC0[, c("PSU", "CASEID", "ATREAT", "MONTH", "YEAR")]
  acc_i$data_year <- i
  acc_i$batch <- acc_i$MONTH + (i - 2009) * 12
  
  oa_i <- OA[OA$ROLE == 1,
             c("PSU", "CASEID", "CASENO", "AGE", "SEX", "PARUSE",
               "ROLE", "VEHNO")]
  oa_i$data_year <- i
  
  gv_i <- GV[, c("PSU", "CASEID", "LGTCOND", "SPLIMIT", "DRINKING",
                 "TRCTLFCT", "VEHNO")]  # "ALCTEST"
  gv_i$data_year <- i
  
  acc <- rbind(acc, acc_i)
  oa  <- rbind(oa, oa_i)
  gv  <- rbind(gv, gv_i)
}

df0 <- merge(
  oa, gv,
  by = c("data_year", "PSU", "CASEID", "VEHNO"),
  all = FALSE
)

df1 <- merge(
  df0, acc,
  by = c("data_year", "PSU", "CASEID"),
  all = FALSE
)

summary(df1)

# Delete NAs
df <- na.omit(df1)
summary(df)

## Create variables:
# Response Y
summary(df$ATREAT) 
df$ATREAT[df$ATREAT != 1] <- 0
df$ATREAT <- factor(df$ATREAT)

# Covariates
summary(df$AGE)
age <- rep("middle", length(df$AGE))
age[df$AGE < 21] <- "young"
age[df$AGE > 64] <- "old"
df$AGE <- factor(age)

summary(df$SEX)
df$SEX[df$SEX != 1] <- 0
df$SEX <- factor(df$SEX)   # 1 = MALE

summary(df$PARUSE)
sum(df$PARUSE == 1 | df$PARUSE == 10)  
df$PARUSE[df$PARUSE != 0] <- 1
df$PARUSE <- factor(df$PARUSE)

summary(df$LGTCOND)
df$LGTCOND[df$LGTCOND != 1] <- 0
# In LS(2020) LGTCOND = 1 means Not daylight
df$LGTCOND <- factor(1 - df$LGTCOND)

summary(df$SPLIMIT)
sum(df$SPLIMIT == 0)  # 0 = No Limit
# Continuous covariate in L&S(2020):
df$SPLIMIT[df$SPLIMIT == 0] <- 130

summary(df$DRINKING)
sum(df$DRINKING == 7)  
df$DRINKING[df$DRINKING == 7] <- NA
df$DRINKING <- factor(df$DRINKING)

# Traffic control function: 0 (no), 1 (not working), 2 (yes)
summary(df$TRCTLFCT)   
df$TRCTLFCT[df$TRCTLFCT == 2] <- 1    # no vs rest (broken + working)
df$TRCTLFCT <- factor(df$TRCTLFCT)

# Delete NAs
df <- na.omit(df)    # Final dataset

# Total observations
nrow(df)

###############################################################
### Model fitting
library(MASS)
library(mvtnorm)
library(detectseparation)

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
  if(type == "binomial_p") out <- exp(2*dnorm(eta, log = TRUE) - pnorm(eta, log.p = TRUE) -
                                        pnorm(eta, lower.tail = FALSE, log.p = TRUE))
  if(type == "poisson") out <- exp(eta)
  out
}

#####################################################################
### Functions to obtain CSs excluding the first batch

# MCS
Robbins17 <- function(results, index, mu0 = 0, tau20 = 1, epsilon = 0.20) { 
  betahat_seq <- results$betahat[, index]
  v2n <- (results$se[, index])^2
  
  B <- length(betahat_seq)
  
  out_seq <- matrix(NA, nrow = B, ncol = 2)
  dn <- sqrt(v2n* (log((tau20 + v2n) / v2n) + (betahat_seq - mu0)^2 / (tau20 + v2n) - 
                     2 * log(epsilon)))
  
  out_seq[, 1] <- betahat_seq - dn
  out_seq[, 2] <- betahat_seq + dn

  list(cs = out_seq[-1, ])
}

# EMCS
Robbins17opt <- function(results, index, epsilon = 0.20) { 
  mu0 <- (results$betahat[1, index])
  tau20 <- ((results$se[1, index])^2)
  
  betahat_seq <- results$betahat[, index]
  v2n <- (results$se[, index])^2
  
  B <- length(betahat_seq)
  
  mu0v <- rep(mu0, B)
  tau20v <- rep(tau20, B)
  
  out_seq <- matrix(NA, nrow = B, ncol = 2)
  dn <- sqrt(v2n * (log((tau20v + v2n) / v2n) + 
                      (betahat_seq - mu0v)^2 / (tau20v + v2n) - 
                      2 * log(epsilon)))
  
  out_seq[, 1] <- betahat_seq - dn
  out_seq[, 2] <- betahat_seq + dn
  
  list(cs = out_seq[-1, ])
}

# WALD
Wald <- function(results, index, alpha = 0.05) { 
  betahat_seq <- results$betahat[, index]
  v2n <- (results$se[, index])^2
  
  B <- length(betahat_seq)
  
  out_wald <- matrix(NA, nrow = B, ncol = 2)
  dn_std <- sqrt(v2n) * qnorm(1 - alpha/2)
  out_wald[, 1] <- betahat_seq - dn_std
  out_wald[, 2] <- betahat_seq + dn_std
  
  list(ci = out_wald[-1, ])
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
Ramdas9opt <- function(results, n_vec, nstar = 1000, index, 
                       epsilon = 0.20) { 
  betahat_seq <- results$betahat[, index]
  se <- (results$se[, index])
  
  B <- length(betahat_seq)
  
  out_seq <- matrix(NA, nrow = B, ncol = 2)
  
  sum_n <- cumsum(n_vec)
  
  rhostar <- rho_tuned(nstar = nstar, eps = epsilon)
  dn <- se * sqrt(sum_n) * sqrt(((sum_n + rhostar)/sum_n^2) * 
                                  log((sum_n + rhostar)/(rhostar * epsilon^2)))
  
  out_seq[, 1] <- betahat_seq - dn
  out_seq[, 2] <- betahat_seq + dn
  
  list(cs = out_seq[-1, ])
}

########
## With brglm in second batch
library(brglm2)
library(detectseparation)
RenewGLM_inNew <- function(B, dataframe, type, init = NA, p,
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

  ###  Preliminary batch b = 0
  data_0 <- dataframe[dataframe$batch == 1, ]
  y <- as.numeric(as.character(data_0$ATREAT))
  X <- model.matrix(~ AGE + SEX + PARUSE + LGTCOND + SPLIMIT + DRINKING + TRCTLFCT, data = data_0)
  n_batches[1] <- length(y)
  if(intercept == FALSE) {
    X <- X[, -1]
  }

  if (type == "binomial") separ0 <- detectseparation::detect_separation(X, y,
                                                     family = binomial("logit"))$coefficients
  if (type == "binomial_p") separ0 <- detectseparation::detect_separation(X, y,
                                                       family = binomial("probit"))$coefficients

  fit_b0 <- glm(y ~ X, family = type)
  out[1, , 1] <- summary(fit_b0)$coefficients[, 1]
  out[1, , 2] <- summary(fit_b0)$coefficients[, 2]

  ####

  for(b in 2:B) {
    if(b == 2) {
      data_b <- dataframe[dataframe$batch == b, ]
      y <- as.numeric(as.character(data_b$ATREAT))
      X <- model.matrix(~ AGE + SEX + PARUSE + LGTCOND + SPLIMIT + DRINKING + TRCTLFCT, 
                        data = data_b)
      n_batches[b] <- length(y)
      if(intercept == FALSE) {
        X <- X[, -1]
      }
      # Check for separation in second batch
      if (type == "binomial") separ1 <- detectseparation::detect_separation(X, y,
                                       family = binomial("logit"))$coefficients
      if (type == "binomial_p") separ1 <- detectseparation::detect_separation(X, y,
                                         family = binomial("probit"))$coefficients
      
      fit_b2 <- glm(y ~ X, family = type, method = "brglmFit")
      betahat <- summary(fit_b2)$coefficients[, 1]
      out[2, , 1] <- betahat
      # sd <- summary(fit_b2)$coefficients[, 2]
      # out[2, , 2] <- sd
    }
    else {
      data_b <- dataframe[dataframe$batch == b, ]
      y <- as.numeric(as.character(data_b$ATREAT))
      X <- model.matrix(~ AGE + SEX + PARUSE + LGTCOND + SPLIMIT + DRINKING + TRCTLFCT, data = data_b)
      n_batches[b] <- length(y)
      if(intercept == FALSE) {
        X <- X[, -1]
      }
      betahat_old <- betahat
      
      # record W in a list form rather than a matrix to simplify calculation
      W <- invlinkdiv(X, betahat_old, type = type)
      H <- cp(X, y, W)
      
      U <- chol(sum2 + H)
      L <- t(U)
      
      for(r in 1:max_iter) {
        g_0 <- t(crossprod((y - invlink(X, betahat, type)), X))
        g_1 <- -t(crossprod((betahat - betahat_old), sum2))
        g <- g_0 + g_1
        
        d_beta <- backsolve(U, forwardsolve(L, g))
        df_beta <- crossprod(g, d_beta)
        if(abs(df_beta) < tol) break
        else betahat <- betahat + d_beta
      }
      out[b, , 1] <- betahat
    }
    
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
  list(out = out, n_batches = n_batches, sep = rbind(separ0, separ1))
}

####
B <- max(df$batch)
p <- 9
nb.vec <- as.numeric(unname(table(df$batch)))

res_seq <- RenewGLM_inNew(B = B, dataframe = df, type = "binomial", 
                          init = NA, p = 9, intercept = TRUE)

betahat_seq <- res_seq$out[, , 1]
se_seq <- res_seq$out[, , 2]  
sep_seq <- res_seq$sep
# There is separation on Young var in second batch (b = 1)

res <- c()
res$betahat <- betahat_seq
res$se <- se_seq
res$n_batches <- res_seq$n_batches

