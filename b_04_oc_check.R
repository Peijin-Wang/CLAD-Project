# CLAD Project Aim 2
# II. Design Considerations
# Checking operating characteristics under optimal N/B/n_cc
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
lambda_id <- as.numeric(args[1]); #lambda_id <- 1
job_id <- as.numeric(args[2]); #job_id <- 1

# setwd("/Users/wangpeijin/Desktop/RA/CLAD/simulation/20260403")

# (1) generate parameter settings
param_01 <- readRDS("b_01_param.rds") %>% filter(B == 1)
param_02 <- readRDS("b_02_param.rds")
param_03 <- readRDS("b_03_param.rds")

scenarios <- rbind(param_01, param_02, param_03)
scenarios <- rbind(scenarios, scenarios %>% mutate(lambda = 0))
scenarios$case <- seq_len(nrow(scenarios))

scenarios <- scenarios %>% filter(lambda == unique(lambda)[lambda_id])

# (3) parallel computing
comb <- function(x, ...) {  
  mapply(rbind,x,...,SIMPLIFY=FALSE)
}

OUT <- foreach(i = 1:cluster, .combine = "comb", .multicombine = TRUE, .packages = c("dplyr","tibble")) %dopar% {
  source("01_funs.R")
  source("01_one_iter.R")

  start_seed <- (job_id - 1) * (nsim * cluster) + nsim * (i - 1) + 1
  end_seed   <- (job_id - 1) * (nsim * cluster) + nsim * (i - 1) + nsim
  
  res <- tibble()
  for(iter in start_seed:end_seed) {
    set.seed(iter)
    for(s in seq_len(nrow(scenarios))) {
      scenario <- scenarios[s,]; case <- scenario$case
      
      ec_results <- readRDS(paste0("ec_results/ec_results_", scenario$baseline, ".rds"))
      out <- one_iter_design_verify(scenario, ec_results)
      
      res <- rbind(res, out$output %>% mutate(case = case, iter = iter))
    }
  }
  list(res = res)
}

# Save separately if you like
write_csv(OUT$res, file = paste0("b_04_simulations/res_", lambda_id, "_", job_id, ".csv"))
