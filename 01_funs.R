# CLAD Project Aim 2
# Data generating functions and models
#
# 2026-4-3

library(tidyverse)
library(RBesT)
library(rjags)
library(lme4)
library(overlapping) # overlap
library(mvtnorm)     # used in Box's pvalue

# Get EC summary statistics ####
# baseline: "ideal", "pract1", "pract2"
gen_ec_fun <- function(baseline) {
  # read EC data
  if(baseline == "ideal")  {ctot <- readRDS("data/ctot_ideal.rds");  ltog <- readRDS("data/ltog_ideal.rds")}
  if(baseline == "pract1") {ctot <- readRDS("data/ctot_pract1.rds"); ltog <- readRDS("data/ltog_pract1.rds")}
  if(baseline == "pract2") {ctot <- readRDS("data/ctot_pract2.rds"); ltog <- readRDS("data/ltog_pract2.rds")}
  
  ec <- data.frame(A = 0, Z = 0,
                   y = c(ctot$y_fev1, ltog$y_fev1)/1000, 
                   ec_id = c(rep(1, nrow(ctot)), rep(2, nrow(ltog))))
  
  # fit mixed effect model to get summary statistics
  fit <- lmer(y ~ 1 + (1|ec_id), data = ec)
  mu_ec <- fixef(fit)
  sd_ec <- sqrt(attr( VarCorr(fit)$ec_id, "stddev")^2 + sigma(fit)^2)
  
  return(list(mu_ec = mu_ec, sd_ec = sd_ec, ec = ec))
}

# Generate RCT data ####
#' @param n RCT sample size
#' @param B RCT allocation ratio
#' @param n_t Treatment arm sample size
#' @param n_cc Concurrent control sample size
#' @param mu_ec EC outcome sample mean (L)
#' @param sd_ec EC outcome sample SD (L)
#' @param d_mu mu_cc = mu_ec + d_mu
#' @param d_sd sd_cc = sd_ec * d_sd
#' @param lambda RCT treatment effect
gen_rct_fun <- function(n = NA, B = NA, n_t = NA, n_cc = NA, mu_ec, sd_ec, d_mu, d_sd, lambda = 0) {
  # RCT sample size: (1) n and B (2) n_t and n_cc
  if(!is.na(n_t) && !is.na(n_cc)) {
    n <- n_t + n_cc
  }else {
    n_cc <- round(n/(B + 1))
    n_t  <- n - n_cc
  }
  # RCT parameter
  mu_cc <- mu_ec + d_mu
  sd_cc <- sd_ec * d_sd
  # RCT data
  A <- c(rep(0, n_cc), rep(1, n_t))
  y <- c(rnorm(n_cc, mu_cc, sd_cc), rnorm(n_t, mu_cc + lambda, sd_cc))
  rct <- data.frame(A, Z = 1, y)
  
  return(rct)
}

# No borrowing ####
#' @param data dataframe: RCT data
#' 
#' @return list
#' post_summary: posterior summary statistics
#' pred: posterior predictive distribution of b0
#' var_b_trt: variance of posterior distribution of b_trt
no_borrow_fun <- function(data) {
  # jags data
  X <- as.matrix(cbind(1, data$A))
  colnames(X) <- c("Intercept", "A")
  jags_data   <- list(n = nrow(data), p = ncol(X), X = X, y = data$y)
  
  # compile model
  model <- jags.model(file = "jags/no_borrow.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params    <- c("beta", "pred")
  samples   <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  # post dist summary
  post_summary <- data.frame(b0.m = s_samples$statistics["beta[1]","Mean"], b0.sd = s_samples$statistics["beta[1]","SD"], 
                             b0.cl = s_samples$quantiles["beta[1]","2.5%"], b0.cu = s_samples$quantiles["beta[1]","97.5%"],
                             b_trt.m = s_samples$statistics["beta[2]","Mean"], b_trt.sd = s_samples$statistics["beta[2]","SD"], 
                             b_trt.cl = s_samples$quantiles["beta[2]","2.5%"], b_trt.cu = s_samples$quantiles["beta[2]","97.5%"]) %>% 
    mutate(post_p = mean(samples[[1]][,"beta[2]"] > 0),
           ess = 0)
  
  pred <- samples[,"pred"][[1]]
  
  return(list(post_summary = post_summary, pred = pred, var_b_trt = post_summary$b_trt.sd^2))
} 

# Full borrowing ####
#' @param rct dataframe: RCT data
#' @param ec dataframe: EC data
#' @param var_b_trt0 numeric: variance of treatment effect from no borrowing (reference)
#' 
#' @return dataframe: posterior summary statistics
full_borrow_fun <- function(rct, ec, var_b_trt0) {
  # combine rct and ec data
  data <- rbind(rct, ec %>% dplyr::select(-ec_id))
  
  # fit reference model
  output <- no_borrow_fun(data)
  
  # ESS
  update_ess <- pmax(nrow(rct) * (var_b_trt0 / output$var_b_trt - 1), 0)
  # post summary statistics with updated ess
  post_summary <- output$post_summary %>% mutate(ess = update_ess)
  
  return(post_summary)
}

# Test-then-pool ####
#' @param rct dataframe: RCT data
#' @param ec dataframe: EC data
#' @param var_b_trt0 numeric: variance of treatment effect from no borrowing (reference)
#' 
#' @return list
#' post_summary: posterior summary statistics
#' n_ec: number of ec being used
test_then_pool_fun <- function(rct, ec, var_b_trt0, alpha = 0.05){
  ec_ids <- unique(ec$ec_id)
  
  # two-sample t test
  select_ec <- NULL
  for(i in 1:length(ec_ids)) {
    ec_i    <- ec %>% filter(ec_id == ec_ids[i]) %>% dplyr::select(-ec_id)
    dt_test <- rbind(rct %>% filter(A == 0), ec_i)
    fit     <- lm(y ~ Z, data = dt_test)
    pval    <- summary(fit)$coef["Z", "Pr(>|t|)"]
    # include EC if we fail to reject H0 (no significant drift)
    select_ec <- c(select_ec, as.numeric(pval >= alpha))
  }
  
  # pool RCT with selected ECs only
  combine <- rbind(rct, ec %>% filter(ec_id %in% ec_ids[as.logical(select_ec)]) %>% 
                     dplyr::select(-ec_id))
  # fit reference model
  output <- no_borrow_fun(combine)
  
  # ESS
  update_ess <- pmax(nrow(rct) * (var_b_trt0 / output$var_b_trt - 1), 0)
  # post summary statistics with updated ess
  post_summary <- output$post_summary %>% mutate(ess = update_ess)
  
  return(list(post_summary = post_summary, n_ec = sum(select_ec)))
}

# rMAP prior ####
## (1) (unweighted) MAP prior ####
#'
#' @description
#' Generate MAP prior using EC data
#' 
#' @param ec ec dataframe: EC data
#' @return MAP prior
my_map_fun <- function(ec) {
  ## jags data
  X <- as.matrix(rep(1, nrow(ec)), nrow = nrow(ec))
  colnames(X) <- c("Intercept")
  jags_data   <- list(n = nrow(ec), p = ncol(X), X = X, y = ec$y, 
                      trial_id = ec$ec_id, H = max(ec$ec_id))
  
  ## compile model
  model <- jags.model(file = "jags/map.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  ## draw samples
  params    <- "beta_new"
  samples   <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  ## parametric approx MAP
  map_b0 <- automixfit(samples[[1]][,"beta_new"], type = "norm")
  
  return(map_b0)
}

## (2) ppp weight of rMAP ####
#' @description
#' Compute wR using ppp
#'
#' @param map MAP prior
#' @param rct dataframe: RCT data
#' @param ec dataframe: EC data
#' @param wR_seq vector: wR candidates
#' 
#' @return Scalar for weight.
wR_fun <- function(map, rct, ec, wR_seq = seq(0.1, 1, 0.1), gamma = 0.85) {
  # data preparation
  Y <- rct$y; X <- rct$A
  sd_ec <- sd(ec$y)
  
  # obtain wR
  pval <- NULL
  for (w in wR_seq) {
    rmap <- robustify(map, weight = w, mean = 0, sigma = 100)
    rmap_pred <- preddist(rmap, n = 1000, sigma = sd_ec) # predictive distribution
    
    T0   <- mean(Y[X == 0])          # sufficient stat of CC
    f_t0 <- dmix(rmap_pred, T0)    # predictive prior density from EC at T=t0
    f_t  <- dmix(rmap_pred, rmix(rmap_pred, n = 1000))
    pval <- c(pval, mean(f_t <= f_t0))
  }
  
  final.ind <- which(pval > gamma)
  pos_wR    <- wR_seq[final.ind]
  
  wR <- ifelse(length(pos_wR) == 0, 1, min(pos_wR))
  return(wR)
}

## (3) rMAP prior ####
#' @param map MAP prior
#' @param rct dataframe: RCT data
#' @param var_b_trt0 numeric: variance of treatment effect from no borrowing (reference)
#' @param weight numeric: weight of vague component in rMAP prior
#' 
#' @return list
#' post_summary: posterior summary statistics
rmap_fun <- function(map, rct, var_b_trt0, weight = 0.1) {
  # (1) generate rMAP prior
  rmap <- robustify(map, weight = weight, mean = 0, sigma = 100)
  
  # (2) rMAP
  ## jags data
  X <- as.matrix(cbind(1, rct$A))
  colnames(X) <- c("Intercept", "A")
  jags_data   <- list(n = nrow(rct), p = ncol(X), X = X, y = rct$y,
                      rmap = rmap, dd = ncol(rmap))
  
  ## compile model
  model <- jags.model(file = "jags/rmap.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  ## draw samples
  params    <- "beta"
  samples   <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  ## post dist summary
  post_summary <- data.frame(b0.m = s_samples$statistics["beta[1]","Mean"], b0.sd = s_samples$statistics["beta[1]","SD"], 
                             b0.cl = s_samples$quantiles["beta[1]","2.5%"], b0.cu = s_samples$quantiles["beta[1]","97.5%"],
                             b_trt.m = s_samples$statistics["beta[2]","Mean"], b_trt.sd = s_samples$statistics["beta[2]","SD"], 
                             b_trt.cl = s_samples$quantiles["beta[2]","2.5%"], b_trt.cu = s_samples$quantiles["beta[2]","97.5%"]) %>% 
    mutate(post_p = mean(samples[[1]][,"beta[2]"] > 0),
           ess = pmax(nrow(rct) * (var_b_trt0 / b_trt.sd^2 - 1), 0))
  
  return(post_summary)
}


# commensurate prior ####
#' @param rct dataframe: RCT data
#' @param ec dataframe: EC data
#' @param var_b_trt0 numeric: variance of treatment effect from no borrowing (reference)
#' 
#' @return dataframe: posterior summary statistics
cp_fun <- function(rct, ec, var_b_trt0) {
  # spike-and-slab prior hyper parameters
  p0 <- 0.5; Sl <- 0.1; Su <- 2; K <- 5000
  
  ## jags data
  X <- as.matrix(cbind(1, rct$A))
  colnames(X) <- c("Intercept", "A")
  
  H <- length(unique(ec$ec_id))
  XEC <- as.matrix(rep(1, nrow(ec)), nrow = nrow(ec))
  colnames(XEC) <- c("Intercept")
  
  jags_data <- list(n = nrow(rct), p = ncol(X), X = X, y = rct$y,
                    nEC = nrow(ec), H = H, XEC = XEC, yEC = ec$y, trial_id = ec$ec_id,
                    p0 = p0, Sl = Sl, Su = Su, K = K)
  
  ## compile model
  model <- jags.model(file = "jags/cp.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  ## draw samples
  params <- c("beta","index")
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  ## post dist summary
  post_summary <- data.frame(b0.m = s_samples$statistics["beta[1]","Mean"], b0.sd = s_samples$statistics["beta[1]","SD"], 
                             b0.cl = s_samples$quantiles["beta[1]","2.5%"], b0.cu = s_samples$quantiles["beta[1]","97.5%"],
                             b_trt.m = s_samples$statistics["beta[2]","Mean"], b_trt.sd = s_samples$statistics["beta[2]","SD"], 
                             b_trt.cl = s_samples$quantiles["beta[2]","2.5%"], b_trt.cu = s_samples$quantiles["beta[2]","97.5%"]) %>% 
    mutate(post_p = mean(samples[[1]][,"beta[2]"] > 0),
           ess = pmax(nrow(rct) * (var_b_trt0 / b_trt.sd^2 - 1), 0))
  
  slab <- s_samples$statistics["index","Mean"]
  
  return(list(post_summary = post_summary, slab = slab))
}


# Summary stat of output ####
#' @param summary dataframe: post summary statistics
#' @param b0 numeric: true intercept
#' @param b_trt numeric: true treatment effect
#' 
#' @return dataframe: add bias and MSE of intercept and treatment effects, reject H0
output_fun <- function(summary, b0, b_trt) {
  # bias
  b0.bias <- summary$b0.m - b0
  b_trt.bias <- summary$b_trt.m - b_trt
  # mse
  b0.mse <- (summary$b0.m - b0)^2
  b_trt.mse <- (summary$b_trt.m - b_trt)^2
  # reject H0
  rej <- (summary$b_trt.cl > 0 | summary$b_trt.cu < 0)
  
  output <- cbind(summary, data.frame(b0.bias, b_trt.bias, b0.mse, b_trt.mse, rej))
  
  return(output)
}
