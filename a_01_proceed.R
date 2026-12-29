# CLAD Project Aim 2
# I. Operating Characteristics -- proceed simulation
# 
# 2026-4-3

rm(list = ls())
library(tidyverse)
library(latex2exp)
library(patchwork)
library(ggsci)

setwd("/hpc/home/pw134/ra_clad_sim/20260403")

# 1 summary data ####
summary_output <- function(...) {
  ## (1.1) parameter settings ####
  baseline_values <- "ideal"
  n_values <- 200
  B_values <- c(1,2,3)
  d_mu_values <- c(0, c(0.05, 0.1, 0.2), -c(0.05, 0.1, 0.2))
  d_sd_values <- c(0.8, 1, 1.2)
  lambda_values <- c(0, 0.1, 0.125)
  
  full_scenarios <- expand.grid(baseline = baseline_values, 
                                n = n_values, B = B_values, d_mu = d_mu_values, d_sd = d_sd_values, lambda = lambda_values)
  full_scenarios$case <- seq_len(nrow(full_scenarios))
  
  ## (1.2) load and summarize simulation outputs
  files <- list.files(paste0("a_01_simulations/simulations_res"), pattern = "\\.csv", full.names = T)
  data_list <- lapply(files, read.csv)
  combined <- do.call(rbind, data_list) %>% 
    left_join(full_scenarios, by = "case")
  
  # calibrated power cut off value
  calpow_cut <- function(df, target = 0.05, tol = 5e-4, max_expand = 1e3) {
    cut <- 0 # ci threshold of rejection
    rej <- mean(df$b_trt.cl > cut | df$b_trt.cu < -cut)
    
    while(rej < 0.04 | rej > 0.06) {
      if(rej > 0.06) { cut <- cut + 0.0005} else { cut <- cut - 0.0005}
      rej <- mean(df$b_trt.cl > cut | df$b_trt.cu < -cut)
    }
    cut
  }
  
  # summarize function
  summary_fun <- function(df) {
    df %>% mutate(rej = as.numeric(rej), calpow.rej = as.numeric(calpow.rej)) %>%
      group_by(case, method, B, lambda, d_mu, d_sd) %>% 
      summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  }
  
  # compute caliprated power and take mean summaries
  calpow_all_models <- function(data) {
    keys <- c("case", "method", "B", "lambda", "d_mu", "d_sd")
    # 1) Compute one cutoff per (model, d_mu, d_sd, B) from control (beta.trt == 0)
    cuts <- data %>%
      filter(lambda == 0) %>%
      group_by(across(all_of(keys[-1]))) %>% 
      summarise(calpow.cut = calpow_cut(cur_data()), .groups = "drop")
    
    # 2) Join cutoffs back; compute calpow.rej only for treatment rows
    augmented <- rbind(data %>% left_join(cuts %>% dplyr::select(-lambda), by =  c("method", "B", "d_mu", "d_sd")) %>% 
                         mutate(calpow.rej = if_else(lambda == 0, NA, (b_trt.cl > calpow.cut | b_trt.cu < -calpow.cut))))
    
    # 3) Summarise
    summary_fun(augmented)
  }
  
  summary <- calpow_all_models(combined)
  method_levels <- c("no borrow", "full borrow", "test-then-pool", "rMAP w=0.1", "rMAP w=0.5", "rMAP w=0.9", 
                     "rMAP-ppp", "CP")
  method_labels <- c("No-borrow", "Full-borrow", "Test-then-pool", "rMAP w=0.1", "rMAP w=0.5", "rMAP w=0.9", 
                     "rMAP-ppp", "CP")
  summary$method <- factor(summary$method, levels = method_levels, labels = method_labels)
  summary$B <- factor(summary$B, labels = c("1:1", "2:1", "3:1"))
  summary$d_sd <- factor(summary$d_sd)
  
  return(summary)
}

summary_output_int <- function(...) {
  ## (1.1) parameter settings ####
  baseline_values <- "ideal"
  n_values <- 200
  B_values <- c(1,2,3)
  d_mu_values <- c(0, c(0.05, 0.1, 0.2), -c(0.05, 0.1, 0.2))
  d_sd_values <- c(0.8, 1, 1.2)
  lambda_values <- c(0, 0.1, 0.125)
  
  full_scenarios <- expand.grid(baseline = baseline_values, 
                                n = n_values, B = B_values, d_mu = d_mu_values, d_sd = d_sd_values, lambda = lambda_values)
  full_scenarios$case <- seq_len(nrow(full_scenarios))
  
  ## (1.2) load and summarize simulation outputs
  files <- list.files(paste0("a_01_simulations/simulations_res_int"), pattern = "\\.csv", full.names = T)
  data_list <- lapply(files, read.csv)
  combined <- do.call(rbind, data_list) %>% 
    left_join(full_scenarios, by = "case")
  
  summary <- combined %>% group_by(case, B, lambda, d_mu, d_sd) %>% 
    summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  summary$B <- factor(summary$B, labels = c("1:1", "2:1", "3:1"))

  return(summary)
}

summary <- summary_output()
summary_int <- summary_output_int()


# 2 plot functions ####
## (1) background (overlap) color ####
bg_rects <- readRDS("plots/overlap_rds/bg_rects.rds")
line_pal <- RColorBrewer::brewer.pal(3, "Dark2")
cat_colors <- c(
  "Severe: < 0.75"     = line_pal[1],
  "Moderate: 0.75–0.8" = line_pal[2],
  "Mild: ≥ 0.8"        = line_pal[3],
  "Unknown"            = "grey80"
)

# treatment effect bias
btrtbias_plot_fun <- function(trt, d_sd_values) {
  df <- summary %>% dplyr::filter(lambda == trt, d_sd %in% unique(d_sd)[d_sd_values])
  ggplot() +
    geom_rect(data = bg_rects %>% filter(d_sd %in% unique(d_sd)[d_sd_values]), aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = cat),
              inherit.aes = FALSE, alpha = 0.15, color = NA) +
    geom_point(data = df, aes(x = d_mu, y = b_trt.bias, group = method, color = method)) +
    geom_line(data = df, aes(x = d_mu, y = b_trt.bias, group = method, color = method)) +
    facet_grid(d_sd ~ B, labeller = labeller(
      B = as_labeller(function(x) paste0("Allocation ratio = ", x)),
      d_sd = as_labeller(function(x) paste0("Delta[sigma]==", x), label_parsed)
    )) +
    scale_color_nejm(name = "Method") +
    scale_fill_manual(values = cat_colors, name = "Heterogeneity", drop = FALSE,
                      labels = c(TeX("Severe: $ov < 0.75$"), 
                                 TeX("Moderate: $0.75\\leq ov < 0.8$"),
                                 TeX("Mild: $ov \\geq 0.8$"))) +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "Bias", color = NULL) +
    theme_bw()
}


# treatment effect mse
btrtmse_plot_fun <- function(trt, d_sd_values) {
  df <- summary %>% dplyr::filter(lambda == trt, d_sd %in% unique(d_sd)[d_sd_values])
  ggplot() +
    geom_rect(data = bg_rects %>% filter(d_sd %in% unique(d_sd)[d_sd_values]), aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = cat),
              inherit.aes = FALSE, alpha = 0.15, color = NA) +
    geom_point(data = df, aes(x = d_mu, y = b_trt.mse, group = method, color = method)) +
    geom_line(data = df, aes(x = d_mu, y = b_trt.mse, group = method, color = method)) +
    facet_grid(d_sd ~ B, labeller = labeller(
      B = as_labeller(function(x) paste0("Allocation ratio = ", x)),
      d_sd = as_labeller(function(x) paste0("Delta[sigma]==", x), label_parsed)
    )) +
    scale_color_nejm(name = "Method") +
    scale_fill_manual(values = cat_colors, name = "Heterogeneity", drop = FALSE,
                      labels = c(TeX("Severe: $ov < 0.75$"), 
                                 TeX("Moderate: $0.75\\leq ov < 0.8$"),
                                 TeX("Mild: $ov \\geq 0.8$"))) +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "MSE", color = NULL) +
    theme_bw()
}

# type I error and power
error_plot_fun <- function(trt, y, d_sd_values) {
  df <- summary %>% dplyr::filter(lambda == trt, d_sd %in% unique(d_sd)[d_sd_values])
  ggplot() +
    geom_rect(data = bg_rects %>% filter(d_sd %in% unique(d_sd)[d_sd_values]), 
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = cat),
              inherit.aes = FALSE, alpha = 0.15, color = NA) +
    geom_point(data = df, aes(x = d_mu, y = rej, group = method, color = method)) +
    geom_line(data = df, aes(x = d_mu, y = rej, group = method, color = method)) +
    facet_grid(d_sd ~ B, labeller = labeller(
      B = as_labeller(function(x) paste0("Allocation ratio = ", x)),
      d_sd = as_labeller(function(x) paste0("Delta[sigma]==", x), label_parsed)
    )) +
    scale_color_nejm(name = "Method") +
    scale_fill_manual(values = cat_colors, name = "Heterogeneity", drop = FALSE,
                      labels = c(TeX("Severe: $ov < 0.75$"), 
                                 TeX("Moderate: $0.75\\leq ov < 0.8$"),
                                 TeX("Mild: $ov \\geq 0.8$"))) +
    labs(x = TeX(r'($\Delta_\theta$)'), y = y, color = NULL) +
    theme_bw()
}

# calibrated power
calpow_plot_fun <- function(trt, d_sd_values) {
  df <- summary %>% dplyr::filter(lambda == trt, d_sd %in% unique(d_sd)[d_sd_values])
  ggplot() +
    geom_rect(data = bg_rects %>% filter(d_sd %in% unique(d_sd)[d_sd_values]), 
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = cat),
              inherit.aes = FALSE, alpha = 0.15, color = NA) +
    geom_point(data = df, aes(x = d_mu, y = calpow.rej, group = method, color = method)) +
    geom_line(data = df, aes(x = d_mu, y = calpow.rej, group = method, color = method)) +
    facet_grid(d_sd ~ B, labeller = labeller(
      B = as_labeller(function(x) paste0("Allocation ratio = ", x)),
      d_sd = as_labeller(function(x) paste0("Delta[sigma]==", x), label_parsed)
    )) +
    scale_color_nejm(name = "Method") +
    scale_fill_manual(values = cat_colors, name = "Heterogeneity", drop = FALSE,
                      labels = c(TeX("Severe: $ov < 0.75$"), 
                                 TeX("Moderate: $0.75\\leq ov < 0.8$"),
                                 TeX("Mild: $ov \\geq 0.8$"))) +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "Calibrated power", color = NULL) +
    theme_bw()
}

# ESS
ess_plot_fun <- function(trt, d_sd_values) {
  df <- summary %>% dplyr::filter(lambda == trt,d_sd %in% unique(d_sd)[d_sd_values])
  ggplot() +
    geom_rect(data = bg_rects %>% filter(d_sd %in% unique(d_sd)[d_sd_values]), 
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = cat),
              inherit.aes = FALSE, alpha = 0.15, color = NA) +
    geom_point(data = df, aes(x = d_mu, y = ess, group = method, color = method)) +
    geom_line(data = df, aes(x = d_mu, y = ess, group = method, color = method)) +
    facet_grid(d_sd ~ B, labeller = labeller(
      B = as_labeller(function(x) paste0("Allocation ratio = ", x)),
      d_sd = as_labeller(function(x) paste0("Delta[sigma]==", x), label_parsed)
    )) +
    scale_color_nejm(name = "Method") +
    scale_fill_manual(values = cat_colors, name = "Heterogeneity", drop = FALSE,
                      labels = c(TeX("Severe: $ov < 0.75$"), 
                                 TeX("Moderate: $0.75\\leq ov < 0.8$"),
                                 TeX("Mild: $ov \\geq 0.8$"))) +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "ESS", color = NULL) +
    theme_bw()
}

pdf("plots/sim_plots/sim_combined.pdf", width = 10, height = 11)
(btrtbias_plot_fun(0, c(2)) / 
    btrtmse_plot_fun(0,c(2)) / 
    error_plot_fun(0, "Type I error", c(2))/
    error_plot_fun(0.125, "Power", c(2))) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position = "right")
dev.off()


pdf("plots/sim_plots/bias_0.pdf", width = 9, height = 5)
btrtbias_plot_fun(0, c(1,3))
dev.off()

pdf("plots/sim_plots/mse_0.pdf", width = 9, height = 5)
btrtmse_plot_fun(0, c(1,3))
dev.off()

pdf("plots/sim_plots/error.pdf", width = 9, height = 5)
error_plot_fun(0, "Type I error", c(1,3))
dev.off()

pdf("plots/sim_plots/power.pdf", width = 9, height = 9)
((error_plot_fun(0.1, "Power", c(1,2,3)) + ggtitle("Treatment effect = 0.1")) /
    (error_plot_fun(0.125, "Power", c(1,2)) + ggtitle("Treatment effect = 0.125"))) +
  plot_layout(guides = "collect") & theme(legend.position = "right")
dev.off()

pdf("plots/sim_plots/cal_power.pdf", width = 9, height = 10)
((calpow_plot_fun(0.1, c(1,2,3)) + ggtitle("Treatment effect = 0.1")) /
    (calpow_plot_fun(0.125, c(1,2,3)) + ggtitle("Treatment effect = 0.125"))) +
  plot_layout(guides = "collect") & theme(legend.position = "right")
dev.off()

pdf("plots/sim_plots/ess_0.pdf", width = 9, height = 6)
ess_plot_fun(0, c(1, 2, 3))
dev.off()
