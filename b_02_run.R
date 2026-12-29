# CLAD Project Aim 2
# II. Design Considerations
# (b) Fixed N, change B
#
# 2026-4-3

rm(list = ls())
library(doParallel)
library(foreach)
library(tidyverse)
library(dplyr)

# ---- Parallel setup ----
cluster <- 50   # number of parallel workers
n_sim   <- 10  # simulations per worker per job
cl <- makeCluster(cluster)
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

## ---- Search for B ----
#' @param target_power Definition of optimal power
#' @param tolerance Tolerance level
#' @param grid_increment Grid step for allocation ratio (B) (step 1)
#' @param B_min Smallest allocation ratio (B) to consider
#' @param B_max Largest allocation ratio (B) to consider
find_B_fun <- function(target_power = 0.80, tolerance = 0.005, grid_increment = 1,
                       B_min = 1, B_max = 10,
                       n_sim, cluster,
                       scenario) {
  
  baseline <- scenario$baseline
  n <- scenario$n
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
  
  history <- data.frame(B = numeric(0), power = numeric(0))
  
  # (1) Boundary check: early return if target is outside [n_min, n_max]
  power_B_min <- power_fun(baseline, n, B_min, d_mu, d_sd, lambda, method, n_sim, cluster)
  power_B_max <- power_fun(baseline, n, B_max, d_mu, d_sd, lambda, method, n_sim, cluster)
  
  history <- rbind(history, data.frame(B = c(B_min, B_max), power = c(power_B_min, power_B_max)))
  
  if (power_B_min < target_power + tolerance) return(list(B = B_min, history = history))
  if (power_B_max > target_power - tolerance) return(list(B = B_max, history = history))
  
  # (2) Coarse grid scan: find interval [n_low, n_high] containing the target
  grid_B <- seq(B_min, B_max, by = grid_increment)
  B_low <- B_min; B_high <- B_max
  for (i in 2:length(grid_B)) {
    power <- power_fun(baseline, n, grid_B[i], d_mu, d_sd, lambda, method, n_sim, cluster)
    
    history <- rbind(history, data.frame(B = grid_B[i], power = power))
    
    if (power < target_power) {
      B_low  <- grid_B[i - 1]
      B_high <- grid_B[i]
      break
    }
  }
  
  # (3) Binary search within [n_low, n_high]
  left <- B_low; right <- B_high; mid <- B_low
  while (round(right - left, 1) > 0.5) {
    mid <- round((left + right) / 2, 1)
    
    power_mid <- power_fun(baseline, n, mid, d_mu, d_sd, lambda, method, n_sim, cluster)
    history <- rbind(history, data.frame(B = mid, power = power_mid))
    
    if (abs(power_mid - target_power) < tolerance & power_mid >= target_power) break
    
    if (power_mid >= target_power) {
      left  <- mid
    } else {
      right <- mid 
    }
  }
  
  return(list(B = mid, history = history))
}


# ---- Scenarios ----
lambda   <- 0.125
d_sd <- 1
baseline <- "ideal"

n_values <- 300
d_mu_values <- c(0.05, 0.1, 0.2)
method_values <- c("no-borrow", "full-borrow", "test-then-pool","rMAP", "CP")

scenarios <- expand.grid(baseline = baseline, lambda = lambda, d_sd = d_sd,
                         n = n_values, d_mu = d_mu_values, method = method_values,
                         d_KEEP.OUT.ATTRS = FALSE)
scenarios$case <- seq_len(nrow(scenarios))


args <- commandArgs(TRUE)
n_id <- as.numeric(args[1]); #n_id <- 1
d_mu_id <- as.numeric(args[2]); #d_mu_id <- 1
scenarios <- scenarios %>% filter(n == n_values[n_id] & d_mu == d_mu_values[d_mu_id])

# ---- Run ----
output_B <- output_history <- NULL
for (s in seq_len(nrow(scenarios))) {
  scenario <- scenarios[s, , drop = F]
  
  results <- find_B_fun(n_sim = n_sim, cluster = cluster, scenario = scenario)
  
  output_B <- rbind(output_B, data.frame(B = results$B) %>% mutate(case = scenario$case))
  output_history <- rbind(output_history, results$history %>% mutate(case = scenario$case))
}

write.csv(output_B, file = paste0("b_02_simulations/B/output_B_", n_id, "_", d_mu_id, ".csv"))
write.csv(output_history, file = paste0("b_02_simulations/history/output_history_", n_id, "_", d_mu_id, ".csv"))
