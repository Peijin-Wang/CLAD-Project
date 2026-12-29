# CLAD Project Aim 2
# visualization
#
# 2026-4-3

rm(list = ls())
# --- Core tidyverse + utilities ---
library(dplyr)        # for mutate, filter, rename, rowwise, ungroup, etc.
library(tidyr)        # for crossing(), unnest(), nest(), etc.
library(purrr)        # for map2(), list-column operations
library(stringr)      # for str_glue() in facet labels
library(ggplot2)      # for all plotting
library(RColorBrewer) # for brewer.pal() color palettes
library(ggsci)        # for pal_nejm() (NEJM color palette)
library(overlapping)  # for overlap() to compute density overlap areas
library(latex2exp)    # for TeX() → allows real LaTeX-like math in axis labels
library(kableExtra)

# setwd("/hpc/home/pw134/ra_clad_sim/20260403")
setwd("/Users/wangpeijin/Desktop/RA/CLAD/simulation/20260403")

ec_results <- readRDS(paste0("ec_results/ec_results_ideal.rds"))
dt_ec <- ec_results$dt_ec
mu_ec <- ec_results$mu_ec
sd_ec <- ec_results$sd_ec

d_mu_values <- c(0, c(0.05, 0.1, 0.15, 0.2), -c(0.05, 0.1, 0.15, 0.2))
d_sd_values <- c(0.8, 1, 1.2)

# Simulation setting visualizataion ####
## (1) Density curve comparison ####
# baseline EC setup
ec_labels <- c(`1` = "CTOT-20", `2` = "LTOG")
param_tbl <- tibble(
  ec_id  = 1:2,
  ec_lab = recode(as.character(1:2), !!!ec_labels),
  mu_ec  = mu_ec,
  sd_ec  = sd_ec
)

# repeat EC data across Δμ, Δσ facets
dt_ec_rep <- tidyr::crossing(
  dt_ec %>% mutate(ec_lab = recode(as.character(ec_id), !!!ec_labels)),
  d_mu = d_mu_values,
  d_sd = d_sd_values
)

# grid for CC normal densities
x_df <- param_tbl %>%
  mutate(x = map2(mu_ec - 4 * sd_ec * max(d_sd_values),
                  mu_ec + 4 * sd_ec * max(d_sd_values),
                  ~ seq(.x, .y, length.out = 512))) %>%
  select(ec_id, ec_lab, mu_ec, sd_ec, x)

# compute CC densities (pure normal)
cc_df <- tidyr::crossing(param_tbl, d_mu = d_mu_values, d_sd = d_sd_values) %>%
  left_join(x_df, by = c("ec_id", "ec_lab", "mu_ec", "sd_ec")) %>%
  mutate(mu_cc = mu_ec + d_mu,
         sd_cc = sd_ec * d_sd) %>%
  rowwise() %>%
  mutate(density = list(dnorm(x, mean = mu_cc, sd = sd_cc))) %>%
  ungroup() %>%
  unnest(c(x, density)) %>%
  mutate(series = "CC")

# labels for facets
mu_lvls <- sort(unique(d_mu_values))
sd_lvls <- sort(unique(d_sd_values))
lab_mu <- function(v) str_glue("Delta[theta]=={format(v, nsmall = 2)}")
lab_sd <- function(v) str_glue("Delta[sigma]=={format(v, nsmall = 1)}")
cc_df <- cc_df %>%
  mutate(d_mu_lab = factor(lab_mu(d_mu), levels = lab_mu(mu_lvls)),
         d_sd_lab = factor(lab_sd(d_sd), levels = lab_sd(sd_lvls)))
dt_ec_rep <- dt_ec_rep %>%
  mutate(d_mu_lab = factor(lab_mu(d_mu), levels = lab_mu(mu_lvls)),
         d_sd_lab = factor(lab_sd(d_sd), levels = lab_sd(sd_lvls)))

# plot (empirical EC + theoretical CC)
cols <- pal_nejm()(8)
pdf("plots/other_plots/para_ideal.pdf", width = 8, height = 8)
ggplot() +
  geom_density(data = dt_ec_rep %>% filter(!(d_mu %in% c(-0.15,0.15))), aes(x = y, color = ec_lab), linewidth = .8) +
  geom_line(data = cc_df %>% filter(!(d_mu %in% c(-0.15,0.15))), aes(x = x, y = density, color = series), linewidth = .9) +
  facet_grid(d_mu_lab ~ d_sd_lab, labeller = label_parsed) +
  scale_color_manual(values = c("CTOT-20" = cols[1], "LTOG" = cols[2], "CC" = cols[3]), name = NULL) +
  labs(x = "Change in FEV1 from baseline to 26 weeks (L)", y = "Density") +
  theme_bw() +
  theme(legend.position = "bottom")
dev.off()


## (2) overlap illustration ####
# overlap area dataframe
ovl_df <- readRDS("plots/overlap_rds/ovl_df.rds")

# palettes
line_pal <- brewer.pal(3, "Dark2")
ovl_min <- min(ovl_df$ovl, na.rm = TRUE)
ovl_max <- max(ovl_df$ovl, na.rm = TRUE)

# plot
pdf("plots/other_plots/define_ov.pdf", width = 8, height = 4.5)
ggplot(ovl_df, aes(x = d_mu, y = d_sd)) +
  geom_tile(aes(fill = ovl)) +
  geom_tile(aes(color = cat), fill = NA, linewidth = 2.0, alpha = 0.8) +
  scale_fill_gradient(limits = c(ovl_min, ovl_max),
                      low = "white", high = pal_nejm()(3)[2],
                      name = "Overlap Area (OV)") +
  scale_color_manual(values = c("Severe: < 0.75" = line_pal[1],
                                "Moderate: 0.75–0.8" = line_pal[2],
                                "Mild: ≥ 0.8" = line_pal[3]),
                     labels = c(TeX("Severe: $OV < 0.75$"), 
                                TeX("Moderate: $0.75\\leq OV < 0.8$"),
                                TeX("Mild: $OV \\geq 0.8$")),
                     name = "Heterogeneity") +
  labs(x = TeX("$\\Delta_\\theta$"), y = TeX("$\\Delta_\\sigma$")) +
  # guides(fill  = guide_colorbar(title.position = "top", barwidth = 8, order = 1),
  #        color = guide_legend(title.position = "top", nrow = 1, order = 2)) +
  theme_bw() +
  theme(legend.position = "bottom",legend.box = "vertical",legend.box.just = "left")
dev.off()



# EC Summary Statistics ####
read_summary <- function(file, label) {
  r  <- readRDS(file)
  dt <- r$dt_ec
  mu <- r$mu_ec; sdv <- r$sd_ec
  n1 <- sum(dt$ec_id == 1)
  n2 <- sum(dt$ec_id == 2)
  s1 <- dt %>% filter(ec_id == 1) %>% summarise(m = mean(y, na.rm = TRUE), s = sd(y, na.rm = TRUE))
  s2 <- dt %>% filter(ec_id == 2) %>% summarise(m = mean(y, na.rm = TRUE), s = sd(y, na.rm = TRUE))
  mu_ec_mean <- mean(as.numeric(mu), na.rm = TRUE)
  sd_ec_mean <- mean(as.numeric(sdv), na.rm = TRUE)
  tibble(
    Baseline = label,
    n1 = n1,
    `id=1 mean (sd)` = sprintf("%.3f (%.3f)", s1$m, s1$s),
    n2 = n2,
    `id=2 mean (sd)` = sprintf("%.3f (%.3f)", s2$m, s2$s),
    n  = n1 + n2,
    `mu_ec (sd_ec)`  = sprintf("%.3f (%.3f)", mu_ec_mean, sd_ec_mean)
  )
}

dir_base <- "ec_results"
tbl <- bind_rows(
  read_summary(file.path(dir_base, "ec_results_ideal.rds"),  "Ideal"),
  read_summary(file.path(dir_base, "ec_results_pract1.rds"), "Pract1"),
  read_summary(file.path(dir_base, "ec_results_pract2.rds"), "Pract2")
)

# --- Generate LaTeX table ---
tbl %>%
  kable(format = "latex", booktabs = TRUE)

