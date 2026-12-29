# CLAD Project Aim 2
# II. Design Considerations
#
# 2026-4-3

rm(list = ls())
library(tidyverse)
library(latex2exp)
library(patchwork)
library(ggsci)
library(kableExtra)

 setwd("/hpc/home/pw134/ra_clad_sim/20260403")

# ---- 1) Fixed B, change N ----
## ---- Parameter settings ----
lambda   <- 0.125
d_sd     <- 1
baseline <- "ideal"

B_values <- c(1, 2, 3)
d_mu_values <- c(0.05, 0.1, 0.2)
method_values <- c("no-borrow", "full-borrow", "test-then-pool","rMAP", "CP")

scenarios <- expand.grid(baseline = baseline, lambda = lambda, d_sd = d_sd,
                         B = B_values, d_mu = d_mu_values, method = method_values,
                         KEEP.OUT.ATTRS = FALSE)
scenarios$case <- seq_len(nrow(scenarios))


## ---- Read simulation results ----
files <- list.files(paste0("b_01_simulations/n"), pattern = "\\.csv", full.names = T)
data_list <- lapply(files, read.csv)
combined_n <- do.call(rbind, data_list) %>% left_join(scenarios, by = "case")

saveRDS(combined_n %>% dplyr::select(-case) %>% mutate(n_t = NA, n_cc = NA), 
     file = "b_01_param.rds")

## ---- Make plots ----
# add savings
no_borrow <- combined_n %>% filter(method == "no-borrow") %>%
  group_by(B) %>% 
  summarise(N_max = mean(n),.groups = "drop")
summary_n <- combined_n %>% left_join(no_borrow, by = "B") %>% 
  mutate(savings = round(N_max - n)) %>% 
  filter(method != "no-borrow" & B == 1) %>% 
  mutate(method = factor(method, labels = c("Full-borrow", "Test-then-pool", "rMAP-ppp", "CP")),
         d_mu = factor(d_mu, labels = c("Mild", "Moderate", "Severe")))

p1_1 <- ggplot(summary_n, aes(x = factor(method), fill = factor(d_mu), color = factor(d_mu))) +
  geom_bar(aes(y = N_max), stat = "identity", position = position_dodge(width = 0.9),
           fill = NA, linetype = "dashed", linewidth = 0.5) + 
  geom_bar(aes(y = n), stat = "identity", position = position_dodge(width = 0.9),
           alpha = 0.8) +
  geom_text(aes(y = n + 5, label = savings),
            position = position_dodge(width = 0.9), size = 3, vjust = 0,
            fontface = "bold", alpha = 1) +
  # facet_wrap(~ B,
  #            labeller = labeller(
  #              B = as_labeller(function(x) paste0("Allocation ratio = ", x)))) +
  scale_fill_brewer(palette = "Dark2") +
  scale_color_brewer(palette = "Dark2") +
  labs(x = "Method", y = "RCT sample size", color = "Heterogeneity",
       fill = "Heterogeneity") +
  #ylim(c(0, 500)) +
  theme_bw() +
  theme(legend.position = "bottom")



# ---- 2) Fix N, change B ----
## ---- Parameter settings ----
lambda <- 0.125
d_sd <- 1
baseline <- "ideal"

n_values <- 300
d_mu_values <- c(0.05, 0.1, 0.2)
method_values <- c("no-borrow", "full-borrow", "test-then-pool","rMAP", "CP")

scenarios <- expand.grid(baseline = baseline, lambda = lambda, d_sd = d_sd,
                         n = n_values, d_mu = d_mu_values, method = method_values,
                         KEEP.OUT.ATTRS = FALSE)
scenarios$case <- seq_len(nrow(scenarios))


## ---- Read simulation results ----
files <- list.files(paste0("b_02_simulations/B"), pattern = "\\.csv", full.names = T)
data_list <- lapply(files, read.csv)
combined_B <- do.call(rbind, data_list) %>% left_join(scenarios, by = "case")

saveRDS(combined_B %>% dplyr::select(-case) %>% mutate(n_t = NA, n_cc = NA), 
        file = "b_02_param.rds")

## ---- Make plots ----
no_borrow <- combined_B %>% filter(method == "no-borrow") %>% 
  group_by(n) %>% 
  summarise(B_ref = mean(B), .groups = "drop") %>% 
  mutate(n_cc_ref = n/(B_ref + 1))
  
summary_B <- combined_B %>% left_join(no_borrow, by = "n") %>% 
  filter(method != "no-borrow") %>% 
  mutate(method = factor(method, labels = c("Full-borrow", "Test-then-pool", "rMAP-ppp", "CP")),
         d_mu = factor(d_mu, labels = c("Mild", "Moderate", "Severe")),
         n_cc = round(n/(B+1)),
         n_t = n - n_cc,
         savings = n_cc_ref - n_cc)


ggplot(summary_B, aes(x = factor(method), fill = factor(d_mu), color = factor(d_mu))) +
  # geom_bar(aes(y = N_max), stat = "identity", position = position_dodge(width = 0.9),
  #          fill = NA, linetype = "dashed", linewidth = 0.5) + 
  geom_bar(aes(y = B), stat = "identity", position = position_dodge(width = 0.9),
           alpha = 0.8) +
  # geom_text(aes(y = n + 10, label = savings),
  #           position = position_dodge(width = 0.9), size = 3, vjust = 0,
  #           fontface = "bold", alpha = 1) +
  # facet_wrap(~ B,
  #            labeller = labeller(
  #              B = as_labeller(function(x) paste0("Allocation ratio = ", x)))) +
  scale_fill_brewer(palette = "Dark2") +
  scale_color_brewer(palette = "Dark2") +
  labs(x = "Method", y = "Allocation ratio", color = "Heterogeneity",
       fill = "Heterogeneity") +
  #ylim(c(0, 500)) +
  theme_bw() +
  theme(legend.position = "bottom")


p2_1 <- ggplot(summary_B, aes(x = factor(method), fill = factor(d_mu), color = factor(d_mu))) +
  geom_bar(aes(y = n_cc_ref), stat = "identity", position = position_dodge(width = 0.9),
           fill = NA, linetype = "dashed", linewidth = 0.5) +
  geom_bar(aes(y = n_cc), stat = "identity", position = position_dodge(width = 0.9),
           alpha = 0.8) +
  geom_text(aes(y = n_cc + 10, label = savings),
            position = position_dodge(width = 0.9), size = 3, vjust = 0,
            fontface = "bold", alpha = 1) +
  # geom_text(aes(y = n_cc + 10, label = paste0(B,":1")),
  #           position = position_dodge(width = 0.9), size = 3, vjust = 0,
  #           fontface = "bold", alpha = 1) +
  geom_label(aes(y = n_cc + 1, label = paste0(B,":1")),
             position = position_dodge(width = 0.9), size = 3, vjust = 0, alpha = 0.4) +
  # facet_wrap(~ B,
  #            labeller = labeller(
  #              B = as_labeller(function(x) paste0("Allocation ratio = ", x)))) +
  scale_fill_brewer(palette = "Dark2") +
  scale_color_brewer(palette = "Dark2") +
  labs(x = "Method", y = "CC sample size", color = "Heterogeneity",
       fill = "Heterogeneity") +
  theme_bw() +
  theme(legend.position = "bottom")


# ---- 3) Fixed n_t, change n_cc ----
## ---- Parameter settings ----
lambda <- 0.125
d_sd <- 1
baseline <- "ideal"

n_t_values <- c(100, 200, 300)
d_mu_values <- c(0.05, 0.1, 0.2)
method_values <- c("no-borrow", "full-borrow", "test-then-pool","rMAP", "CP")

scenarios <- expand.grid(baseline = baseline, lambda = lambda, d_sd = d_sd,
                         n_t = n_t_values, d_mu = d_mu_values, method = method_values,
                         KEEP.OUT.ATTRS = FALSE)
scenarios$case <- seq_len(nrow(scenarios))


## ---- Read simulation results ----
files <- list.files(paste0("b_03_simulations/n_cc"), pattern = "\\.csv", full.names = T)
data_list <- lapply(files, read.csv)
combined_n_cc <- do.call(rbind, data_list) %>% left_join(scenarios, by = "case")

saveRDS(combined_n_cc %>% dplyr::select(-case) %>% mutate(n = NA, B = NA),
        file = "b_03_param.rds")

## ---- Make plots ----
no_borrow <- combined_n_cc %>% filter(method == "no-borrow") %>% 
  group_by(n_t) %>% 
  summarise(n_cc_ref = mean(n_cc), .groups = "drop")

summary_n_cc <- combined_n_cc %>% left_join(no_borrow, by = "n_t") %>% 
  filter(method != "no-borrow") %>% 
  mutate(method = factor(method, labels = c("Full-borrow", "Test-then-pool", "rMAP-ppp", "CP")),
         d_mu = factor(d_mu, labels = c("Mild", "Moderate", "Severe")),
         savings = n_cc_ref - n_cc)


p3_1 <- ggplot(summary_n_cc, aes(x = factor(method), fill = factor(d_mu), color = factor(d_mu))) +
  geom_bar(aes(y = n_cc_ref), stat = "identity", position = position_dodge(width = 0.9),
           fill = NA, linetype = "dashed", linewidth = 0.5) +
  geom_bar(aes(y = n_cc), stat = "identity", position = position_dodge(width = 0.9),
           alpha = 0.8) +
  geom_text(aes(y = n_cc + 5, label = savings),
            position = position_dodge(width = 0.9), size = 3, vjust = 0,
            fontface = "bold", alpha = 1) +
  # facet_wrap(~ B,
  #            labeller = labeller(
  #              B = as_labeller(function(x) paste0("Allocation ratio = ", x)))) +
  scale_fill_brewer(palette = "Dark2") +
  scale_color_brewer(palette = "Dark2") +
  labs(x = "Method", y = "CC sample size", color = "Heterogeneity",
       fill = "Heterogeneity") +
  #ylim(c(0, 500)) +
  theme_bw() +
  theme(legend.position = "bottom")


##########
param_01 <- readRDS("b_01_param.rds") %>% filter(B == 1) %>% mutate(param = 1)
param_02 <- readRDS("b_02_param.rds") %>% mutate(param = 2)
param_03 <- readRDS("b_03_param.rds") %>% mutate(param = 3)

scenarios <- rbind(param_01, param_02, param_03)
scenarios <- rbind(scenarios, scenarios %>% mutate(lambda = 0))
scenarios$case <- seq_len(nrow(scenarios))

files <- list.files(paste0("b_04_simulations"), pattern = "\\.csv", full.names = T)
data_list <- lapply(files, read.csv)
combined <- do.call(rbind, data_list) %>% 
  mutate(rej = as.numeric(rej)) %>% 
  group_by(case, model) %>% 
  summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>% 
  left_join(scenarios, by = "case") %>% 
  mutate(abs_b_trt.bias = abs(b_trt.bias)) %>% 
  mutate(method = factor(method, labels = c("No-borrow", "Full-borrow", "Test-then-pool", "rMAP-ppp", "CP")),
         d_mu = factor(d_mu, labels = c("Mild", "Moderate", "Severe")))

nejm_selected <- c("No-borrow" = pal_nejm()(8)[1], "Full-borrow" = pal_nejm()(8)[2],
                   "Test-then-pool" = pal_nejm()(8)[3], "rMAP-ppp" = pal_nejm()(8)[7],
                   "CP" = pal_nejm()(8)[8])

# ---- 1) Fixed B, change N ----
summary1 <- rbind(combined %>% filter(param == 1 & model == "no-borrow" & method == "No-borrow"),
                  combined %>% filter(param == 1 & model != "no-borrow"))

# no borrowing results
no_borrow <- summary1 %>% filter(lambda == 0, method == "No-borrow") %>%
  dplyr::select(d_mu, baseline_bias = abs_b_trt.bias, baseline_mse = b_trt.mse)
# complete results
df_plot <- summary1 %>% filter(lambda == 0) %>% left_join(no_borrow, by = "d_mu")
# background color
bg_grid <- no_borrow %>%
  rowwise() %>%
  reframe({ 
    bias_seq <- seq(0, max(df_plot$abs_b_trt.bias) * 1.1, by = 0.001)
    mse_seq  <- seq(0, max(df_plot$b_trt.mse) * 1.1,      by = 0.001)
    expand.grid(
      d_mu       = d_mu,
      bg_bias    = bias_seq,
      bg_mse     = mse_seq,
      baseline_bias = baseline_bias,
      baseline_mse  = baseline_mse
    )
  }) %>%
  mutate(score = sqrt(pmax(bg_bias - baseline_bias, 0)^2 + pmax(bg_mse  - baseline_mse,  0)^2))

p1_2 <- ggplot() +
  geom_tile(data = bg_grid, aes(x = bg_bias, y = bg_mse, fill = score),
            width = 0.001, height = 0.001) +
  scale_fill_gradient(low  = "#F7FBFF",high = "#08306B", guide = "none") +
  geom_vline(data = no_borrow, aes(xintercept = baseline_bias),
             linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_hline(data = no_borrow, aes(yintercept = baseline_mse),
             linetype = "dashed", color = "gray40", linewidth = 0.5) +
  ggnewscale::new_scale_fill() +
  geom_point(data = df_plot,
             aes(x = abs_b_trt.bias, y = b_trt.mse, size = n, fill = method),
             shape = 21, alpha = 0.6) +
  ggrepel::geom_label_repel(data = df_plot,
                            aes(x = abs_b_trt.bias, y = b_trt.mse,
                                label = round(rej, 2),
                                fill = method),
                            size = 2.5,
                            fontface = "bold",
                            color = "white",                      # text color
                            alpha = 0.8,
                            label.size = 0.3,
                            show.legend = FALSE,
                            max.overlaps = Inf,                   # always show all labels
                            box.padding = 0.5,                    # space between labels
                            point.padding = 0.3,                  # space between label and dot
                            segment.color = "gray50",             # line connecting label to dot
                            segment.size = 0.3,
                            force = 2) + 
  scale_fill_manual(values = nejm_selected, name = NULL) +  
  scale_size_continuous(range = c(3, 12), guide = "none") +
  guides(fill = guide_legend(override.aes = list(size = 6))) +
  facet_wrap(~ d_mu, labeller = labeller(
    d_mu = as_labeller(function(x) paste0(x, " heteorogeneity"))
  )) +
  labs(x = "Absolute bias", y = "MSE") +
  theme_bw() +
  theme(legend.position = "bottom")


# ---- 2) Fixed N, change B ----
summary2 <- rbind(combined %>% filter(param == 2 & model == "no-borrow" & method == "No-borrow"),
                  combined %>% filter(param == 2 & model != "no-borrow")) %>% 
  mutate(n_cc = n/(B+1))

# no borrowing results
no_borrow <- summary2 %>% filter(lambda == 0, method == "No-borrow") %>%
  dplyr::select(d_mu, baseline_bias = abs_b_trt.bias, baseline_mse = b_trt.mse)
# complete results
df_plot <- summary2 %>% filter(lambda == 0) %>% left_join(no_borrow, by = "d_mu")
# background color
bg_grid <- no_borrow %>%
  rowwise() %>%
  reframe({ 
    bias_seq <- seq(0, max(df_plot$abs_b_trt.bias) * 1.1, by = 0.001)
    mse_seq  <- seq(0, max(df_plot$b_trt.mse) * 1.1,      by = 0.001)
    expand.grid(
      d_mu       = d_mu,
      bg_bias    = bias_seq,
      bg_mse     = mse_seq,
      baseline_bias = baseline_bias,
      baseline_mse  = baseline_mse
    )
  }) %>%
  mutate(score = sqrt(pmax(bg_bias - baseline_bias, 0)^2 + pmax(bg_mse  - baseline_mse,  0)^2))

p2_2 <- ggplot() +
  geom_tile(data = bg_grid, aes(x = bg_bias, y = bg_mse, fill = score),
            width = 0.001, height = 0.001) +
  scale_fill_gradient(low  = "#F7FBFF",high = "#08306B", guide = "none") +
  geom_vline(data = no_borrow, aes(xintercept = baseline_bias),
             linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_hline(data = no_borrow, aes(yintercept = baseline_mse),
             linetype = "dashed", color = "gray40", linewidth = 0.5) +
  ggnewscale::new_scale_fill() +
  geom_point(data = df_plot,
             aes(x = abs_b_trt.bias, y = b_trt.mse, size = n_cc, fill = method),
             shape = 21, alpha = 0.6) +
  ggrepel::geom_label_repel(data = df_plot,
                            aes(x = abs_b_trt.bias, y = b_trt.mse,
                                label = round(rej, 2),
                                fill = method),
                            size = 2.5,
                            fontface = "bold",
                            color = "white",                      # text color
                            alpha = 0.8,
                            label.size = 0.3,
                            show.legend = FALSE,
                            max.overlaps = Inf,                   # always show all labels
                            box.padding = 0.5,                    # space between labels
                            point.padding = 0.3,                  # space between label and dot
                            segment.color = "gray50",             # line connecting label to dot
                            segment.size = 0.3,
                            force = 2) + 
  scale_fill_manual(values = nejm_selected, name = NULL) +  
  scale_size_continuous(range = c(3, 12), guide = "none") +
  guides(fill = guide_legend(override.aes = list(size = 6))) +
  facet_wrap(~ d_mu, labeller = labeller(
    d_mu = as_labeller(function(x) paste0(x, " heteorogeneity"))
  )) +
  labs(x = "Absolute bias", y = "MSE") +
  theme_bw() +
  theme(legend.position = "bottom")



# ---- 3) Fixed n_t, change n_cc ----
summary3 <- rbind(combined %>% filter(param == 3 & model == "no-borrow" & method == "No-borrow"),
                  combined %>% filter(param == 3 & model != "no-borrow"))

# no borrowing results
no_borrow <- summary3 %>% filter(lambda == 0, method == "No-borrow") %>%
  dplyr::select(d_mu, baseline_bias = abs_b_trt.bias, baseline_mse = b_trt.mse)
# complete results
df_plot <- summary3 %>% filter(lambda == 0) %>% left_join(no_borrow, by = "d_mu")
# background color
bg_grid <- no_borrow %>%
  rowwise() %>%
  reframe({ 
    bias_seq <- seq(0, max(df_plot$abs_b_trt.bias) * 1.1, by = 0.001)
    mse_seq  <- seq(0, max(df_plot$b_trt.mse) * 1.1,      by = 0.001)
    expand.grid(
      d_mu       = d_mu,
      bg_bias    = bias_seq,
      bg_mse     = mse_seq,
      baseline_bias = baseline_bias,
      baseline_mse  = baseline_mse
    )
  }) %>%
  mutate(score = sqrt(pmax(bg_bias - baseline_bias, 0)^2 + pmax(bg_mse  - baseline_mse,  0)^2))

p3_2 <- ggplot() +
  geom_tile(data = bg_grid, aes(x = bg_bias, y = bg_mse, fill = score),
            width = 0.001, height = 0.001) +
  scale_fill_gradient(low  = "#F7FBFF",high = "#08306B", guide = "none") +
  geom_vline(data = no_borrow, aes(xintercept = baseline_bias),
             linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_hline(data = no_borrow, aes(yintercept = baseline_mse),
             linetype = "dashed", color = "gray40", linewidth = 0.5) +
  ggnewscale::new_scale_fill() +
  geom_point(data = df_plot,
             aes(x = abs_b_trt.bias, y = b_trt.mse, size = n_cc, fill = method),
             shape = 21, alpha = 0.6) +
  ggrepel::geom_label_repel(data = df_plot,
                            aes(x = abs_b_trt.bias, y = b_trt.mse,
                                label = round(rej, 2),
                                fill = method),
                            size = 2.5,
                            fontface = "bold",
                            color = "white",                      # text color
                            alpha = 0.8,
                            label.size = 0.3,
                            show.legend = FALSE,
                            max.overlaps = Inf,                   # always show all labels
                            box.padding = 0.5,                    # space between labels
                            point.padding = 0.3,                  # space between label and dot
                            segment.color = "gray50",             # line connecting label to dot
                            segment.size = 0.3,
                            force = 2) + 
  scale_fill_manual(values = nejm_selected, name = NULL) +  
  scale_size_continuous(range = c(3, 12), guide = "none") +
  guides(fill = guide_legend(override.aes = list(size = 6))) +
  facet_wrap(~ d_mu, labeller = labeller(
    d_mu = as_labeller(function(x) paste0(x, " heteorogeneity"))
  )) +
  labs(x = "Absolute bias", y = "MSE") +
  theme_bw() +
  theme(legend.position = "bottom")



pdf("plots/design_plots/design_n.pdf", width = 7, height = 8)
(p1_1 / p1_2) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
dev.off()

pdf("plots/design_plots/design_B.pdf", width = 7, height = 8)
(p2_1 / p2_2) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
dev.off()

pdf("plots/design_plots/design_n_cc.pdf", width = 7, height = 8)
(p3_1 / p3_2) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
dev.off()

###########
row1 <- ((p1_1 + ggtitle("a.")) / p1_2) +
  plot_layout(guides = "collect", widths = 1) &
  theme(legend.position = "bottom")

row2 <- ((p2_1 + ggtitle("b.")) / p2_2) +
  plot_layout(guides = "collect", widths = 1) &
  theme(legend.position = "bottom")

row3 <- ((p3_1 + ggtitle("c.")) / p3_2) +
  plot_layout(guides = "collect", widths = 1) &
  theme(legend.position = "bottom")
pdf("plots/design_plots/design.pdf", width = 10, height = 24)
wrap_elements(row1) / wrap_elements(row2) / wrap_elements(row3) +
  plot_layout(heights = c(1, 1, 1))
dev.off()



############


# ---- 5) Fixed B, change N (bad parameters) ----
## ---- Parameter settings ----
lambda   <- 0.125
d_sd     <- 1
baseline <- "ideal"

B_values <- c(1, 2, 3)
d_mu_values <- c(-0.05, -0.1, -0.2)
method_values <- c("no-borrow", "full-borrow", "test-then-pool","rMAP", "CP")

scenarios <- expand.grid(baseline = baseline, lambda = lambda, d_sd = d_sd,
                         B = B_values, d_mu = d_mu_values, method = method_values,
                         KEEP.OUT.ATTRS = FALSE)
scenarios$case <- seq_len(nrow(scenarios))


## ---- Read simulation results ----
files <- list.files(paste0("b_05_simulations/n"), pattern = "\\.csv", full.names = T)
data_list <- lapply(files, read.csv)
combined_n <- do.call(rbind, data_list) %>% left_join(scenarios, by = "case")

output_tb <- combined_n %>% 
  mutate(method = factor(method, labels = c("No-borrow", "Full-borrow", "Test-then-pool",
                                            "rMAP", "Commensurate prior"))) %>% 
  select(method, d_mu, n) %>% 
  pivot_wider(names_from = d_mu, values_from = n)

output_tb %>% kable(format = "latex", booktabs = T, escape = F)
           
