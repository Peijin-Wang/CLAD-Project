# CLAD Project Aim 2
# One iteration functions: 
#
# 2025-10-22

# Construct MAP prior ----
one_iter_ec <- function(parlist) {
  baseline <- parlist$baseline
  
  # generate summary statistics of ec
  summary_ec <- gen_ec_fun(baseline)
  dt_ec <- summary_ec$ec
  mu_ec <- summary_ec$mu_ec
  sd_ec <- summary_ec$sd_ec
  
  # MAP
  map <- my_map_fun(dt_ec)
  
  return(list(mu_ec = mu_ec, sd_ec = sd_ec, dt_ec = dt_ec, map = map))
}

# One iteration functions for operating characteristics ----
one_iter <- function(parlist, ec_results) {
  # parameter settings
  n <- parlist$n; B <- parlist$B        
  n_t <- NA; n_cc <- NA
  lambda <- parlist$lambda
  d_mu <- parlist$d_mu
  d_sd <- parlist$d_sd
  
  # results from ec as additional parameter settings
  mu_ec <- ec_results$mu_ec
  sd_ec <- ec_results$sd_ec
  dt_ec <- ec_results$dt_ec
  map <- ec_results$map
  
  # generate rct data
  mu_cc <- mu_ec + d_mu
  dt_rct <- gen_rct_fun(n = n, B = B, n_t = n_t, n_cc = n_cc,
                        mu_ec = mu_ec, sd_ec = sd_ec, d_mu = d_mu, d_sd = d_sd, lambda = lambda)
  
  # no borrowing
  no_borrow <- no_borrow_fun(dt_rct)
  output_no_borrow <- output_fun(no_borrow$post_summary, mu_cc, lambda)
  var_b_trt0 <- no_borrow$var_b_trt
  pred <- no_borrow$pred
  
  # full borrowing
  full_borrow <- full_borrow_fun(dt_rct, dt_ec, var_b_trt0)
  output_full_borrow <- output_fun(full_borrow, mu_cc, lambda)
  
  # test-then-pool
  test_then_pool <- test_then_pool_fun(dt_rct, dt_ec, var_b_trt0)
  output_test_then_pool <- output_fun(test_then_pool$post_summary, mu_cc, lambda)
  
  # rMAP
  wR_map <- wR_fun(map, dt_rct, dt_ec)
  output_rmap <- NULL
  for(wR in c(0.1, 0.5, 0.9, wR_map)) {
    rmap <- rmap_fun(map, dt_rct, var_b_trt0, wR)
    output_rmap <- rbind(output_rmap,
                         output_fun(rmap, mu_cc, lambda))
  }
  
  # commensurate prior
  cp <- cp_fun(dt_rct, dt_ec, var_b_trt0)
  output_cp <- output_fun(cp$post_summary, mu_cc, lambda)
  
  output <- cbind(data.frame(method = c("no borrow", "full borrow", "test-then-pool",
                                        "rMAP w=0.1", "rMAP w=0.5", "rMAP w=0.9", "rMAP-ppp", 
                                        "CP")),
                  rbind(output_no_borrow, output_full_borrow, output_test_then_pool,
                        output_rmap, output_cp))
  
  output_int <- data.frame(rmap_wR = wR_map)
  
  return(list(output = output, output_int = output_int))
}

# One iteration function for operating characteristics to check design results ----
one_iter_design_verify <- function(parlist, ec_results) {
  # parameter settings
  n <- parlist$n; B <- parlist$B            
  n_t <- parlist$n_t; n_cc <- parlist$n_cc # optional: (1) n, B or (2) n_t, n_cc
  lambda <- parlist$lambda
  d_mu <- parlist$d_mu
  d_sd <- parlist$d_sd
  method <- parlist$method
  
  # results from ec as additional parameter settings
  mu_ec <- ec_results$mu_ec
  sd_ec <- ec_results$sd_ec
  dt_ec <- ec_results$dt_ec
  map <- ec_results$map
  
  # generate rct data
  mu_cc <- mu_ec + d_mu
  dt_rct <- gen_rct_fun(n = n, B = B, n_t = n_t, n_cc = n_cc,
                        mu_ec = mu_ec, sd_ec = sd_ec, d_mu = d_mu, d_sd = d_sd, lambda = lambda)
  
  # no borrowing
  no_borrow <- no_borrow_fun(dt_rct)
  output_no_borrow <- output_fun(no_borrow$post_summary, mu_cc, lambda)
  var_b_trt0 <- no_borrow$var_b_trt
  pred <- no_borrow$pred
  
  if (method == "no-borrow") {
    output_model <- output_no_borrow
  }else if (method == "full-borrow") {
    # full borrowing
    full_borrow <- full_borrow_fun(dt_rct, dt_ec, var_b_trt0)
    output_model <- output_fun(full_borrow, mu_cc, lambda)
  }else if (method == "test-then-pool") {
    # test-then-pool
    test_then_pool <- test_then_pool_fun(dt_rct, dt_ec, var_b_trt0)
    output_model <- output_fun(test_then_pool$post_summary, mu_cc, lambda)
  }else if (method == "rMAP") {
    # rMAP
    wR <- wR_fun(map, dt_rct, dt_ec)
    rmap <- rmap_fun(map, dt_rct, var_b_trt0, wR)
    output_model <- output_fun(rmap, mu_cc, lambda)
  }else if (method == "CP") {
    # commensurate prior
    cp <- cp_fun(dt_rct, dt_ec, var_b_trt0)
    output_model <- output_fun(cp$post_summary, mu_cc, lambda)
  }
  
  output <- cbind(data.frame(model = c("no-borrow", as.character(method))),
                  rbind(output_no_borrow, output_model))
  
  return(list(output = output))
}


# one_iter_rct <- function(parlist, ec_results) {
#   # parlist <- data.frame(#n = 200,
#   #                       #B = 1,
#   #                       n_t = 20,
#   #                       n_cc = 200,
#   #                       lambda = 0,
#   #                       d_mu = 0,
#   #                       d_sd = 1)
#   
#   # parameter settings
#   n <- parlist$n; B <- parlist$B            
#   n_t <- parlist$n_t; n_cc <- parlist$n_cc # optional: (1) n, B or (2) n_t, n_cc
#   lambda <- parlist$lambda
#   d_mu <- parlist$d_mu
#   d_sd <- parlist$d_sd
#   
#   # results from ec as additional parameter settings
#   mu_ec <- ec_results$mu_ec
#   sd_ec <- ec_results$sd_ec
#   dt_ec <- ec_results$dt_ec
#   map <- ec_results$map
#   
#   # generate rct data
#   mu_cc <- mu_ec + d_mu
#   dt_rct <- gen_rct_fun(n = n, B = B, n_t = n_t, n_cc = n_cc,
#                         mu_ec = mu_ec, sd_ec = sd_ec, d_mu = d_mu, d_sd = d_sd, lambda = lambda)
#   
#   # no borrowing
#   no_borrow <- no_borrow_fun(dt_rct)
#   output_no_borrow <- output_fun(no_borrow$post_summary, mu_cc, lambda)
#   
#   output <- cbind(data.frame(method = c("no borrow")),
#                   rbind(output_no_borrow))
# 
#   return(list(output = output))
# }



