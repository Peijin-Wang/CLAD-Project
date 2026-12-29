# CLAD Project Aim 2
# II. Design Considerations -- bad parameters
# (a) Fixed B, change n
#
# 2026-4-3

rm(list = ls())
library(doParallel)
library(foreach)
library(tidyverse)
library(dplyr)

# ---- Parallel setup ----
cluster <- 50 # number of parallel workers
n_sim   <- 10  # simulations per worker per job
cl      <- makeCluster(cluster)
registerDoParallel(cl)
getDoParWorkers()

# ---- Power calculation functions ----

## ---- Powwer estimation (parallel) ----
#' @param baseline EC baseline type
#' @param n RCT sample size
#' @param B RCT allocation ratio
#' @param n_t Treatment arm sample size
#' @param n_cc Concurrent control sample size
#' @param d_mu mu_cc = mu_ec + d_mu
#' @param d_sd sd_cc = sd_ec * d_sd
#' @param lambda RCT treatment effect
#' @param method EC borrowing method
#' @param n_sim number of simulations per cluster
#' @param cluster number of clusters
power_fun <- function(baseline, n, B, d_mu, d_sd, lambda,
                      method, n_sim, cluster) {
  
  REJ <- foreach(i = 1:cluster, .combine = c, .packages = c("dplyr", "tibble")) %dopar% {
    start_seed <- n_sim * (i - 1) + 1
    end_seed   <- n_sim * i
    
    source("01_funs.R")
    
    # EC input
    if (baseline == "ideal") { ec_input <- readRDS("b_00_ec_input_ideal.rds") }
    if (baseline == "pract1") { ec_input <- readRDS("b_00_ec_input_pract1.rds") }
    ## EC parameters
    mu_ec <- ec_input$mu_ec
    sd_ec <- ec_input$sd_ec
    dt_ec <- ec_input$dt_ec
    map   <- ec_input$map
    
    # RCT parameter
    mu_cc <- mu_ec + d_mu
    
    # Get power
    out <- integer(n_sim)
    k <- 0
    for (iter in start_seed:end_seed) {
      k <- k + 1
      set.seed(iter)
      
      # RCT data
      dt_rct <- gen_rct_fun(n = n, B = B, mu_ec = mu_ec, sd_ec = sd_ec, d_mu = d_mu, d_sd = d_sd, lambda = lambda)
      
      # No borrowing
      no_borrow <- no_borrow_fun(dt_rct)
      var_b_trt0 <- no_borrow$var_b_trt
      pred <- no_borrow$pred
      
      if (method == "no-borrow") {
        output <- output_fun(no_borrow$post_summary, mu_cc, lambda)
      }else if (method == "full-borrow") {
        full_borrow <- full_borrow_fun(dt_rct, dt_ec, var_b_trt0)
        output      <- output_fun(full_borrow, mu_cc, lambda)
      }else if (method == "test-then-pool") {
        test_then_pool <- test_then_pool_fun(dt_rct, dt_ec, var_b_trt0)
        output         <- output_fun(test_then_pool$post_summary, mu_cc, lambda)
      }else if (method == "rMAP") {
        wR <- wR_fun(map, dt_rct, dt_ec)
        rmap   <- rmap_fun(map, dt_rct, var_b_trt0, wR)
        output <- output_fun(rmap, mu_cc, lambda)
      }else if (method == "CP") {
        cp     <- cp_fun(dt_rct, dt_ec, var_b_trt0)
        output <- output_fun(cp$post_summary, mu_cc, lambda)
      }
      out[k] <- as.integer(output$rej)
    }
    out
  }
  mean(REJ)
}

## ---- Search for n ----
#' @param target_power Definition of optimal power
#' @param tolerance Tolerance level
#' @param grid_increment Sample size grid search (step 1)
#' @param n_min Grid search smallest sample size
#' @param n_max Grid search largest sample size
#' @param increment Sample size increment per step
find_n_fun <- function(target_power = 0.80, tolerance = 0.005, grid_increment = 50,
                       n_min = 100, n_max = 500, increment = 5,
                       n_sim, cluster,
                       scenario) {
  
  baseline <- scenario$baseline
  B <- scenario$B
  d_mu <- scenario$d_mu
  d_sd <- scenario$d_sd
  lambda <- scenario$lambda
  method <- scenario$method
  
  # baseline <- "ideal"
  # B <- 1
  # d_mu <- 0
  # d_sd <- 1
  # lambda <- 0.125
  # method <- "rMAP"
  # n_sim <- 1
  # cluster <- 1
  
  history <- data.frame(n = integer(0), power = numeric(0))
  
  # (1) Boundary check: early return if target is outside [n_min, n_max]
  power_n_min <- power_fun(baseline, n_min, B, d_mu, d_sd, lambda, method, n_sim, cluster)
  power_n_max <- power_fun(baseline, n_max, B, d_mu, d_sd, lambda, method, n_sim, cluster)
  
  history <- rbind(history, data.frame(n = c(n_min, n_max), power = c(power_n_min, power_n_max)))
  
  if (power_n_min > target_power + tolerance) return(list(n = n_min, history = history))
  if (power_n_max < target_power - tolerance) return(list(n = n_max, history = history))
  
  # (2) Coarse grid scan: find interval [n_low, n_high] containing the target
  grid_N <- seq(n_min, n_max, by = grid_increment)
  n_low <- n_min; n_high <- n_max
  for (i in 2:length(grid_N)) {
    power <- power_fun(baseline, grid_N[i], B, d_mu, d_sd, lambda, method, n_sim, cluster)
    
    history <- rbind(history, data.frame(n = grid_N[i], power = power))
    
    if (power >= target_power) {
      n_low <- grid_N[i - 1]
      n_high <- grid_N[i]
      break
    }
  }
  
  # (3) Binary search within [n_low, n_high]
  left <- n_low; right <- n_high; mid <- n_low
  while (right - left > 1) {
    mid <- floor((left + right) / 2)
    
    power_mid <- power_fun(baseline, mid, B, d_mu, d_sd, lambda, method, n_sim, cluster)
    history <- rbind(history, data.frame(n = mid, power = power_mid))
    
    if (abs(power_mid - target_power) < tolerance & power_mid >= target_power) break
    
    if (power_mid < target_power) {
      left  <- mid
    } else {
      right <- mid 
    }
  }
  
  return(list(n = mid, history = history))
}


# ---- Scenarios ----
lambda <- 0.125
d_sd <- 1
baseline <- "ideal"

B_values <- c(1, 2, 3)
d_mu_values <- c(-0.05, -0.1, -0.2)
method_values <- c("no-borrow", "full-borrow", "test-then-pool","rMAP", "CP")

scenarios <- expand.grid(baseline = baseline, lambda = lambda, d_sd = d_sd,
                         B = B_values, d_mu = d_mu_values, method = method_values,
                         d_KEEP.OUT.ATTRS = FALSE)
scenarios$case <- seq_len(nrow(scenarios))


args <- commandArgs(TRUE)
B_id <- as.numeric(args[1]); #B_id <- 1
d_mu_id <- as.numeric(args[2]); #d_mu_id <- 1
scenarios <- scenarios %>% filter(B == B_values[B_id] & d_mu == d_mu_values[d_mu_id])

# ---- Run ----
output_n <- output_history <- NULL
for (s in seq_len(nrow(scenarios))) {
  scenario <- scenarios[s, , drop = F]
  
  results <- find_n_fun(n_sim = n_sim, cluster = cluster, scenario = scenario)
  
  output_n <- rbind(output_n, data.frame(n = results$n) %>% mutate(case = scenario$case))
  output_history <- rbind(output_history, results$history %>% mutate(case = scenario$case))
}

write.csv(output_n, file = paste0("b_05_simulations/n/output_n_", B_id, "_", d_mu_id, ".csv"))
write.csv(output_history, file = paste0("b_05_simulations/history/output_history_", B_id, "_", d_mu_id, ".csv"))
