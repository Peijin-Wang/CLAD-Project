# CLAD Project Aim 2
# I. Operating Characteristics -- run simulation
# 
# 2026-4-3

rm(list = ls())
library(doParallel)
library(foreach)
library(tidyverse)
library(dplyr)

cluster <- 50
nsim <- 2
cl <- makeCluster(cluster)
registerDoParallel(cl)
getDoParWorkers()

args <- (commandArgs(TRUE))
lambda_id <- as.numeric(args[1]); # lambda_id <- 1
job_id <- as.numeric(args[2]); # job_id <- 1

# setwd("/Users/wangpeijin/Desktop/RA/CLAD/simulation/20260403")

# (1) generate parameter settings
baseline_values <- "ideal"
n_values <- 200
B_values <- c(1,2,3)
d_mu_values <- c(0, c(0.05, 0.1, 0.2), -c(0.05, 0.1, 0.2))
d_sd_values <- c(0.8, 1, 1.2)
lambda_values <- c(0, 0.1, 0.125)

full_scenarios <- expand.grid(baseline = baseline_values, 
                              n = n_values, B = B_values, d_mu = d_mu_values, d_sd = d_sd_values, lambda = lambda_values)
full_scenarios$case <- seq_len(nrow(full_scenarios))

scenarios <- full_scenarios %>% filter(lambda == lambda_values[lambda_id])

# (3) parallel computing
comb <- function(x, ...) {  
  mapply(rbind,x,...,SIMPLIFY=FALSE)
}

OUT <- foreach(i = 1:cluster, .combine = "comb", .multicombine = TRUE, .packages = c("dplyr","tibble")) %dopar% {
  source("01_funs.R")
  source("01_one_iter.R")

  start_seed <- (job_id - 1) * (nsim * cluster) + nsim * (i - 1) + 1
  end_seed   <- (job_id - 1) * (nsim * cluster) + nsim * (i - 1) + nsim
  
  res <- res_int <- tibble()
  for(iter in start_seed:end_seed) {
    set.seed(iter)
    for(s in seq_len(nrow(scenarios))) {
      scenarios_s <- scenarios[s,]; case <- scenarios_s$case
      
      ec_results <- readRDS(paste0("ec_results/ec_results_", scenarios_s$baseline, ".rds"))
      out <- one_iter(scenarios_s, ec_results)
      
      res <- rbind(res, out$output %>% mutate(case = case, iter = iter))
      res_int <- rbind(res_int, out$output_int %>% mutate(case = case, iter = iter))
    }
  }
  list(res = res, res_int = res_int)
}

# Save separately if you like
write_csv(OUT$res, file = paste0("a_01_simulations/simulations_res/res", lambda_id, "-", job_id, ".csv"))
write_csv(OUT$res_int, file = paste0("a_01_simulations/simulations_res_int/res_int", lambda_id, "-", job_id, ".csv"))
