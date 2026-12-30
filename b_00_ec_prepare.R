# CLAD Project Aim 2
# II. Design Considerations -- EC outputs
#
# 2026-4-3

rm(list = ls())

library(tidyverse)

setwd("/Users/wangpeijin/Desktop/RA/CLAD/simulation/20260403")

source("01_funs.R")

ec_input_fun <- function(baseline) {
  # generate summary statistics of ec
  summary_ec <- gen_ec_fun(baseline)
  dt_ec <- summary_ec$ec
  mu_ec <- summary_ec$mu_ec
  sd_ec <- summary_ec$sd_ec
  
  # MAP
  map <- my_map_fun(dt_ec)
  
  return(list(mu_ec = mu_ec, sd_ec = sd_ec, dt_ec = dt_ec, map = map))
}

ec_input_ideal <- ec_input_fun("ideal")
ec_input_pract1 <- ec_input_fun("pract1")

saveRDS(ec_input_ideal, "b_00_ec_input_ideal.rds")
saveRDS(ec_input_pract1, "b_00_ec_input_pract1.rds")



